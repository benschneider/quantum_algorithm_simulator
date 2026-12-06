//! Affine address updates and controlled single-wire kernels.
use super::{BasisIndex as B, OnceLock, PauliSectorState as State, C};
use crate::core::{
    circuit::{Circuit, ValidationError},
    compact::gate_parameter,
    gates::target::{h, single},
    types::{Gate, Operation, QubitPrep},
};
use smallvec::SmallVec;
const O: C = C::ZERO;
const U: C = C::ONE;
type Matrix = [C; 4];
type Form = (bool, usize);
type Controls = SmallVec<[Form; 2]>;

fn bit((base, mask): Form, i: usize) -> bool {
    base ^ ((mask & i).count_ones() % 2 != 0)
}
impl State {
    fn form(&self, wire: u32) -> Form {
        let w = u64::from(wire);
        let mut mask = 0;
        for (i, (_, row)) in self.sector.rows.iter().enumerate() {
            mask |= usize::from(row.bit(w)) << i;
        }
        (self.sector.origin.bit(w), mask)
    }

    // XOR a compact affine form into one physical bit. Used only when the
    // enclosing operation is injective on the sector.
    fn toggle(&mut self, wire: u32, (base, mask): Form) {
        let w = u64::from(wire);
        if base {
            let o = &mut self.sector.origin;
            o.set_bit(w, !o.bit(w));
        }
        if mask != 0 {
            for (i, (_, row)) in self.sector.rows.iter_mut().enumerate() {
                if mask >> i & 1 != 0 {
                    row.set_bit(w, !row.bit(w));
                }
            }
            self.sector.decoder = Some(OnceLock::new());
        }
    }

    fn swap(&mut self, a: u32, b: u32) {
        let (c, m) = self.form(a);
        let (d, n) = self.form(b);
        self.toggle(a, (c ^ d, m ^ n));
        self.toggle(b, (c ^ d, m ^ n));
    }

    fn controls(&self, controls: &[u32]) -> Option<Controls> {
        let mut forms = Controls::new();
        for &wire in controls {
            let (base, mask) = self.form(wire);
            if mask == 0 {
                if !base {
                    return None;
                }
                continue;
            }
            if forms.contains(&(!base, mask)) {
                return None;
            }
            if !forms.contains(&(base, mask)) {
                forms.push((base, mask));
            }
        }
        Some(forms)
    }

    fn diagonal(&mut self, target: Form, forms: &[Form], v: [C; 2]) {
        if v == [U, U] {
            return;
        }
        for (i, a) in self.amplitudes.iter_mut().enumerate() {
            if forms.iter().all(|&f| bit(f, i)) {
                *a *= v[usize::from(bit(target, i))];
            }
        }
    }

    fn controlled(&mut self, target: u32, controls: &[u32], m: Matrix) -> Result<(), &'static str> {
        let Some(mut forms) = self.controls(controls) else {
            return Ok(());
        };
        let mut t = self.form(target);
        if m[1] == O && m[2] == O {
            self.diagonal(t, &forms, [m[0], m[3]]);
            return Ok(());
        }
        if m[0] == O && m[3] == O && forms.len() <= 1 {
            self.diagonal(t, &forms, [m[2], m[1]]);
            self.toggle(target, forms.first().copied().unwrap_or((true, 0)));
            return Ok(());
        }
        let flip = B::from(1u8) << target as usize;
        let (u, r) = self.sector.reduce(flip);
        let mut x = usize::try_from(u).unwrap();
        if let Some(w) = r.trailing_zeros() {
            let size = self.amplitudes.len();
            self.append(w, r)?;
            self.amplitudes.resize(size * 2, O);
            x |= size;
            forms = self.controls(controls).unwrap();
            t = self.form(target);
        }
        let stride = 1usize << x.trailing_zeros();
        for block in (0..self.amplitudes.len()).step_by(2 * stride) {
            for i in block..block + stride {
                if !forms.iter().all(|&f| bit(f, i)) {
                    continue;
                }
                let j = i ^ x;
                let (a, b) = if bit(t, i) { (j, i) } else { (i, j) };
                let (l, r) = (self.amplitudes[a], self.amplitudes[b]);
                self.amplitudes[a] = m[0] * l + m[1] * r;
                self.amplitudes[b] = m[2] * l + m[3] * r;
            }
        }
        Ok(())
    }

    fn apply(&mut self, circuit: &Circuit, op: &Operation) -> Result<(), String> {
        let a = gate_parameter(op, &circuit.registry)?;
        let params = usize::from(circuit.registry.get_meta(&op.id).unwrap().is_parametric);
        if op.params.len() != params {
            return Err(format!("Gate {} expects {params} parameters.", op.id));
        }
        if op.id == Gate::SWAP {
            if let [l, r] = op.qubits.as_slice() {
                self.swap(*l, *r);
                return Ok(());
            }
        }
        let m = single(&op.id, a)
            .ok_or_else(|| format!("Gate {} is unsupported by affine sector evolution.", op.id))?;
        let (&target, controls) = op.qubits.split_last().ok_or("missing target")?;
        self.controlled(target, controls, m).map_err(String::from)
    }
}

impl Circuit {
    /// Run a prefix in a growing affine computational-basis sector.
    /// Supports product preparations, H, X, Y, Z, Rx, Ry, Rz, ZPow, CX,
    /// CY, CZ, SWAP, CCNOT, CCZ, CRz, CZPow and CCZPow. Unsupported gates
    /// and explicit matrices return errors. The limit counts complex
    /// amplitudes, excluding metadata and allocator overhead. Gates use
    /// ideal f64 coefficients at the stored circuit parameters.
    /// This is opt-in and has no effect on automatic solver selection.
    pub fn run_pauli_sector_prefix(
        &self,
        step_count: usize,
        max_amplitudes: usize,
    ) -> Result<State, ValidationError> {
        let name = "Affine sector";
        self.validate_compact_input(name)?;
        let error = |s: &str| ValidationError {
            step: 0,
            op_index: 0,
            message: s.to_owned(),
        };
        let mut origin = B::default();
        for (i, p) in self.initial_preps.iter().enumerate() {
            if matches!(p, Some(QubitPrep::One | QubitPrep::Minus)) {
                origin.set_bit(i as u64, true);
            }
        }
        let mut state = State::new(self.num_qubits, origin, max_amplitudes).map_err(error)?;
        for (i, p) in self.initial_preps.iter().enumerate() {
            if matches!(p, Some(QubitPrep::Plus | QubitPrep::Minus)) {
                state.controlled(i as u32, &[], h()).map_err(error)?;
            }
        }
        self.visit_compact_operations(step_count, name, |op| state.apply(self, op))?;
        Ok(state)
    }
}
