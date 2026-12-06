//! Reuse local amplitude products across a real matrix observable on selected addresses.
use super::{Gate, Pauli, ResponsePlan, Result, LIMIT};
use std::collections::BTreeMap;

mod batch;
mod factor;
mod matrix;
mod number;
use matrix::Matrix;
pub use number::{LocalTransition, NumberProjectedPlan};
mod selected;
use factor::Factor;

/// Energy and gradient on the all-zero input. Discovers independent real
/// components before a terminal signed permutation. The supplied observable
/// is real on distinct little-endian addresses and zero elsewhere.
/// There is no projection or renormalization of the state.
///
/// This optional plan supports up to 64 wires. Each component supports
/// up to eight independent bit flips, using at most 256 real amplitudes.
/// Complex components and excessive coefficient tables return an error.
/// Callers may use other evaluators on decline. No molecular encoding is inferred.
pub struct WeightedResponsePlan {
    selected: Option<selected::Layout>,
    factors: Vec<Factor>,
    coeff: Vec<f64>,
    split: usize,
    batch_size: usize,
    params: usize,
}

fn pair(a: usize, b: usize) -> usize {
    let m = a.max(b);
    m * (m + 1) / 2 + a.min(b)
}

fn wires(g: &Gate) -> Result<Vec<usize>> {
    Ok(match g {
        Gate::H(a) | Gate::X(a) | Gate::Z(a) => vec![*a],
        Gate::Cx(a, b) | Gate::Cz(a, b) | Gate::Swap(a, b) => vec![*a, *b],
        Gate::Rotate { string, .. }
            if string.iter().filter(|(_, p)| matches!(p, Pauli::Y)).count() % 2 == 1 =>
        {
            string.iter().map(|(i, _)| *i).collect()
        }
        _ => return Err("weighted response requires real components"),
    })
}

// Record the Pauli axes needed on each wire. CZ is a polynomial in
// Z on each wire, CX in Z on its control and X on its target.
// H, Y and SWAP require a barrier to either X or Z on touched wires.
// This test is sufficient, without trying to find all commuting strings.
fn support(g: &Gate) -> (u64, u64) {
    let bit = |w: usize| 1u64 << w;
    match *g {
        Gate::X(a) => (bit(a), 0),
        Gate::Z(a) | Gate::S(a) | Gate::Sdg(a) => (0, bit(a)),
        Gate::Cz(a, b) => (0, bit(a) | bit(b)),
        Gate::Cx(a, b) => (bit(b), bit(a)),
        Gate::H(a) | Gate::Y(a) => (bit(a), bit(a)),
        Gate::Swap(a, b) => (bit(a) | bit(b), bit(a) | bit(b)),
        Gate::Rotate { ref string, .. } => {
            let (mut x, mut z) = (0, 0);
            for &(w, p) in string {
                if !matches!(p, Pauli::Z) {
                    x |= bit(w)
                }
                if !matches!(p, Pauli::X) {
                    z |= bit(w)
                }
            }
            (x, z)
        }
    }
}

fn movable(g: &Gate) -> bool {
    matches!(
        g,
        Gate::X(_) | Gate::Z(_) | Gate::Cx(..) | Gate::Cz(..) | Gate::Swap(..)
    )
}

fn split(gates: &[Gate]) -> (Vec<&Gate>, Vec<&Gate>) {
    split_where(gates, movable)
}

fn split_where(gates: &[Gate], movable: impl Fn(&Gate) -> bool) -> (Vec<&Gate>, Vec<&Gate>) {
    let (mut x, mut z) = (0, 0);
    let (mut body, mut tail) = (Vec::new(), Vec::new());
    // Keep the original order within both lists. A gate crosses only the
    // retained body to its right. For extraction, each shared wire must
    // have compatible local axes. Thus the gate commutes for all angles.
    for g in gates.iter().rev() {
        let (a, b) = support(g);
        if movable(g) && ((a & z) | (b & x)) == 0 {
            tail.push(g);
        } else {
            body.push(g);
            x |= a;
            z |= b;
        }
    }
    body.reverse();
    tail.reverse();
    (body, tail)
}

fn undo(mut x: u64, gates: &[&Gate]) -> (u64, f64) {
    let mut neg = 0;
    for g in gates.iter().rev() {
        match g {
            Gate::X(a) => x ^= 1 << a,
            Gate::Z(a) => neg ^= (x >> a) & 1,
            Gate::Cz(a, b) => neg ^= (x >> a) & (x >> b) & 1,
            Gate::Cx(a, b) => x ^= ((x >> a) & 1) << b,
            Gate::Swap(a, b) => {
                let v = ((x >> a) ^ (x >> b)) & 1;
                x ^= (v << a) | (v << b);
            }
            _ => unreachable!(),
        }
    }
    (x, if neg != 0 { -1. } else { 1. })
}

type Group<'a> = (Vec<usize>, Vec<&'a Gate>);
fn groups<'a>(n: usize, body: &[&'a Gate]) -> Result<Vec<Group<'a>>> {
    let mut result = Vec::new();
    let mut label: Vec<_> = (0..n).collect();
    let mut owners = Vec::new();
    for g in body {
        let ws = wires(g)?;
        let id = label[ws[0]];
        owners.push(ws[0]);
        for &w in &ws[1..] {
            let prev = label[w];
            for l in &mut label {
                if *l == prev {
                    *l = id;
                }
            }
        }
    }
    let mut groups = BTreeMap::<usize, Vec<usize>>::new();
    for (i, &id) in label.iter().enumerate() {
        groups.entry(id).or_default().push(i);
    }
    for (id, ws) in groups {
        let gs: Vec<_> = body
            .iter()
            .zip(&owners)
            .filter(|(_, w)| label[**w] == id)
            .map(|(g, _)| *g)
            .collect();
        result.push((ws, gs));
    }
    Ok(result)
}

impl WeightedResponsePlan {
    /// The allowance bounds stored f64 coefficients, excluding the supplied
    /// matrix, index metadata, local plans and scratch. If the density tensor
    /// exceeds the allowance, try the nonzero symmetric address pairs.
    pub fn new(
        n: usize,
        params: usize,
        gates: &[Gate],
        addresses: &[u64],
        matrix: &[f64],
        max_coefficients: usize,
    ) -> Result<Self> {
        Self::validate_input(n, params, gates, addresses)?;
        let d = addresses.len();
        if d.checked_mul(d) != Some(matrix.len()) || matrix.iter().any(|x| !x.is_finite()) {
            return Err("invalid weighted observable");
        }
        Self::build(
            n,
            params,
            gates,
            addresses,
            Matrix::Dense(matrix),
            max_coefficients,
        )
    }

    /// Plan a real observable from (row, column, value) entries. Row and
    /// column index the supplied address list. Missing entries are zero.
    /// Duplicate entries add. For a symmetric off-diagonal pair supply
    /// both directions or one entry with their sum. No symmetry is inferred.
    /// The input may be an iterator. Setup stores and sorts O(nonzeros)
    /// entries, with no dense input allocation. The same stored-coefficient
    /// allowance and planner as [Self::new] apply. The domain length must
    /// fit in u32. Duplicate sums can differ at roundoff from assembling
    /// a dense matrix first.
    pub fn new_sparse(
        n: usize,
        params: usize,
        gates: &[Gate],
        addresses: &[u64],
        entries: impl IntoIterator<Item = (usize, usize, f64)>,
        max_coefficients: usize,
    ) -> Result<Self> {
        Self::validate_input(n, params, gates, addresses)?;
        let entries = matrix::canonical(addresses.len(), entries)?;
        Self::build(
            n,
            params,
            gates,
            addresses,
            Matrix::Sparse(&entries),
            max_coefficients,
        )
    }
    fn validate_input(n: usize, params: usize, gates: &[Gate], addresses: &[u64]) -> Result<()> {
        let d = addresses.len();
        if n == 0 || n > 64 || d == 0 || d > u32::MAX as usize {
            return Err("invalid weighted observable");
        }
        let mut sorted = addresses.to_vec();
        sorted.sort_unstable();
        if sorted.windows(2).any(|w| w[0] == w[1]) || (n < 64 && sorted[d - 1] >> n != 0) {
            return Err("invalid observable address");
        }
        // Invoke the standard validator before indexing gate wires.
        ResponsePlan::dimensions(n, params, gates, &[])?;
        Ok(())
    }
    fn build(
        n: usize,
        params: usize,
        gates: &[Gate],
        addresses: &[u64],
        matrix: Matrix<'_>,
        max_coefficients: usize,
    ) -> Result<Self> {
        let (body, tail) = split(gates);
        let mut plan = Self::compile(n, params, &body, &tail, addresses, matrix, max_coefficients);
        if matches!(plan, Err(LIMIT)) {
            // A permutation can increase the number of distinct local
            // addresses for a sparse matrix domain. Preserve admission
            // when the original contiguous suffix fits the caller's budget.
            let end = gates.iter().rposition(|g| !movable(g)).map_or(0, |i| i + 1);
            if end != body.len() {
                let all: Vec<_> = gates.iter().collect();
                plan = Self::compile(
                    n,
                    params,
                    &all[..end],
                    &all[end..],
                    addresses,
                    matrix,
                    max_coefficients,
                );
            }
        }
        if matches!(plan, Err(LIMIT)) {
            return Self::selected(n, params, &body, &tail, addresses, matrix, max_coefficients);
        }
        plan
    }

    fn compile(
        n: usize,
        params: usize,
        body: &[&Gate],
        tail: &[&Gate],
        addresses: &[u64],
        matrix: Matrix<'_>,
        max_coefficients: usize,
    ) -> Result<Self> {
        let d = addresses.len();
        let moved: Vec<_> = addresses.iter().map(|&x| undo(x, tail)).collect();
        let mut factors = Vec::new();
        let mut indices = Vec::new();
        let mut entries = 1usize;
        for (ws, gs) in groups(n, body)? {
            let mask = ws.iter().fold(0u64, |v, w| v | (1 << w));
            let loc: Vec<_> = moved.iter().map(|(x, _)| x & mask).collect();
            let mut used = loc.clone();
            used.sort_unstable();
            used.dedup();
            indices.push(
                loc.iter()
                    .map(|v| used.binary_search(v).unwrap())
                    .collect::<Vec<_>>(),
            );
            let pairs = used.len().checked_mul(used.len() + 1).ok_or(LIMIT)? / 2;
            entries = entries
                .checked_mul(pairs)
                .filter(|&v| v <= max_coefficients && v <= isize::MAX as usize / 8)
                .ok_or(LIMIT)?;
            let mut f = Factor::new(ws, &gs, &used)?;
            f.pairs = pairs;
            factors.push(f);
        }
        let mut coeff = vec![0.; entries];
        matrix.visit(d, |i, j, v| {
            let key = factors
                .iter()
                .zip(&indices)
                .fold(0, |key, (f, idx)| key * f.pairs + pair(idx[i], idx[j]));
            coeff[key] += moved[i].1 * moved[j].1 * v;
            Ok(())
        })?;
        // Split near a square matrix. Keep both partial products in cache
        // and compute the two matrix-vector products for the adjoints.
        let mut p = 1;
        let mut split = 0;
        let mut best = coeff.len();
        for (i, v) in factors.iter().enumerate() {
            p *= v.pairs;
            let cost = p.max(coeff.len() / p);
            if cost < best {
                best = cost;
                split = i + 1
            }
        }
        let batch_size = batch::tile_size(&factors, split);
        Ok(Self {
            selected: None,
            split,
            batch_size,
            factors,
            coeff,
            params,
        })
    }
    pub fn components(&self) -> impl Iterator<Item = &[usize]> {
        self.factors.iter().map(|f| f.wires.as_slice())
    }
    /// Number of separately compiled local Pauli response plans.
    /// The amplitude-based implementation needs none.
    pub fn local_responses(&self) -> usize {
        0
    }
    /// Total number of sector amplitudes in one local forward state per factor.
    /// Excludes density entries, adjoints and other scratch space.
    pub fn local_amplitudes(&self) -> usize {
        self.factors.iter().map(|f| f.size).sum()
    }
    /// True when contraction uses the supplied addresses directly.
    pub fn uses_selected_addresses(&self) -> bool {
        self.selected.is_some()
    }

    pub fn coefficients(&self) -> usize {
        self.coeff.len()
    }

    pub fn evaluate(&self, params: &[f64]) -> Result<(f64, Vec<f64>)> {
        if let Some(layout) = &self.selected {
            return layout.evaluate(self, params);
        }
        let frame = self.forward(params)?;
        let left = frame.l.last().unwrap();
        let right = frame.r.last().unwrap();
        let mut dl = vec![0.; left.len()];
        let mut dr = vec![0.; right.len()];
        contract(&self.coeff, left, right, &mut dl, &mut dr);
        self.reverse(params, frame, dl, dr)
    }

    fn validate(&self, params: &[f64]) -> Result<()> {
        if params.len() != self.params || params.iter().any(|p| !p.is_finite()) {
            return Err("invalid parameters");
        }
        Ok(())
    }
    fn forward(&self, params: &[f64]) -> Result<Frame> {
        self.validate(params)?;
        let mut values = Vec::new();
        let mut tapes = Vec::new();
        for f in &self.factors {
            let (a, j) = f.evaluate(params)?;
            values.push(a);
            tapes.push(j);
        }
        let split = self.split;
        let l = products(&values[..split]);
        let r = products(&values[split..]);
        Ok(Frame {
            values,
            tapes,
            l,
            r,
        })
    }

    fn reverse(
        &self,
        params: &[f64],
        frame: Frame,
        dl: Vec<f64>,
        dr: Vec<f64>,
    ) -> Result<(f64, Vec<f64>)> {
        let split = self.split;
        let Frame {
            values,
            mut tapes,
            l,
            r,
        } = frame;
        let left = l.last().unwrap();
        let energy = left.iter().zip(&dl).map(|(v, w)| v * w).sum();
        let mut gradient = vec![0.; self.params];
        for (start, states, mut adj) in [(0, l, dl), (split, r, dr)] {
            for j in (0..states.len() - 1).rev() {
                let i = start + j;
                let mut dv = vec![0.; values[i].len()];
                let mut next = vec![0.; states[j].len()];
                for ((row, &x), w) in adj.chunks_exact(dv.len()).zip(&states[j]).zip(&mut next) {
                    for (b, &v) in row.iter().enumerate() {
                        dv[b] += x * v;
                        *w += values[i][b] * v;
                    }
                }
                self.factors[i].pullback(
                    std::mem::take(&mut tapes[i]),
                    &dv,
                    params,
                    &mut gradient,
                )?;
                adj = next;
            }
        }
        Ok((energy, gradient))
    }
}
struct Frame {
    values: Vec<Vec<f64>>,
    tapes: Vec<Vec<f64>>,
    l: Vec<Vec<f64>>,
    r: Vec<Vec<f64>>,
}

fn contract(matrix: &[f64], left: &[f64], right: &[f64], dl: &mut [f64], dr: &mut [f64]) {
    #[cfg(target_os = "macos")]
    if matrix.len() >= 4096 && matrix.len() <= i32::MAX as usize {
        #[link(name = "Accelerate", kind = "framework")]
        unsafe extern "C" {
            fn cblas_dgemv(
                order: i32,
                trans: i32,
                m: i32,
                n: i32,
                alpha: f64,
                a: *const f64,
                lda: i32,
                x: *const f64,
                incx: i32,
                beta: f64,
                y: *mut f64,
                incy: i32,
            );
        }
        let (m, n) = (left.len(), right.len());
        assert!(m.checked_mul(n) == Some(matrix.len()) && dl.len() == m && dr.len() == n);
        // SAFETY: row-major m*n matrix, lda=n, contiguous unit-stride vectors,
        // lengths checked above. Nonempty dimensions fit CBLAS int. Outputs
        // are exclusively borrowed and the synchronous call retains no pointers.
        unsafe {
            cblas_dgemv(
                101,
                111,
                m as i32,
                n as i32,
                1.,
                matrix.as_ptr(),
                n as i32,
                right.as_ptr(),
                1,
                0.,
                dl.as_mut_ptr(),
                1,
            );
            cblas_dgemv(
                101,
                112,
                m as i32,
                n as i32,
                1.,
                matrix.as_ptr(),
                n as i32,
                left.as_ptr(),
                1,
                0.,
                dr.as_mut_ptr(),
                1,
            );
        }
        return;
    }
    portable(matrix, left, right, dl, dr)
}
fn portable(matrix: &[f64], left: &[f64], right: &[f64], dl: &mut [f64], dr: &mut [f64]) {
    dr.fill(0.);
    for ((row, &a), v) in matrix.chunks_exact(right.len()).zip(left).zip(dl) {
        *v = nalgebra::DVectorView::from_slice(row, row.len())
            .dot(&nalgebra::DVectorView::from_slice(right, right.len()));
        for (d, &x) in dr.iter_mut().zip(row) {
            *d += a * x
        }
    }
}

fn products(values: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let mut states = vec![vec![1.]];
    for v in values {
        states.push(
            states
                .last()
                .unwrap()
                .iter()
                .flat_map(|&w| v.iter().map(move |x| x * w))
                .collect(),
        );
    }
    states
}

#[cfg(test)]
mod tests {
    use super::*;
    fn rot(wire: usize, slot: usize) -> Gate {
        Gate::Rotate {
            string: vec![(wire, Pauli::Y)],
            slot,
            scale: 1.,
        }
    }
    #[test]
    fn shared_slots_noncontiguous_groups_and_signed_suffix() {
        // Wires 0 and 2 form a component; wire 1 shares a parameter with 0.
        let gates = [
            rot(0, 0),
            Gate::Cx(0, 2),
            rot(1, 0),
            rot(2, 1),
            Gate::Cz(1, 2),
            Gate::X(0),
            Gate::Swap(1, 0),
            Gate::Z(1),
            Gate::Cx(1, 2),
        ];
        // Compare each real Pauli to the existing whole-circuit response.
        let addresses = [5, 2, 3, 4, 0, 7, 1, 6];
        for x in 0..8u64 {
            for z in 0..8u64 {
                let ys = (x & z).count_ones();
                if ys % 2 != 0 {
                    continue;
                }
                let mut m = [0.; 64];
                for (i, &a) in addresses.iter().enumerate() {
                    for (j, &b) in addresses.iter().enumerate() {
                        if a == b ^ x {
                            m[i * 8 + j] = if ((z & b).count_ones() + ys / 2) % 2 == 0 {
                                1.
                            } else {
                                -1.
                            };
                        }
                    }
                }
                let mut obs = vec![];
                for b in 0..3 {
                    match ((x >> b) & 1, (z >> b) & 1) {
                        (1, 0) => obs.push((b, Pauli::X)),
                        (0, 1) => obs.push((b, Pauli::Z)),
                        (1, 1) => obs.push((b, Pauli::Y)),
                        _ => {}
                    }
                }
                let plan = WeightedResponsePlan::new(3, 3, &gates, &addresses, &m, 30).unwrap();
                assert_eq!(
                    plan.components().collect::<Vec<_>>(),
                    [&[0, 2][..], &[1][..]]
                );
                let full = ResponsePlan::new(3, 3, &gates, &obs).unwrap();
                for p in [[0., 0., 0.], [0.3, -1.7, 0.1], [2.9, 0.7, 0.]] {
                    let (e, g) = plan.evaluate(&p).unwrap();
                    let (v, h) = full.evaluate(&p).unwrap();
                    assert!((e - v).abs() < 1e-12);
                    for (a, b) in g.iter().zip(h) {
                        assert!((a - b).abs() < 1e-12)
                    }
                }
            }
        }
    }
    #[test]
    fn adjustable_interaction_joins_components() {
        let mut gates = vec![rot(0, 0), rot(1, 1), Gate::Cz(0, 1)];
        let addresses = [0, 1, 2, 3];
        let mut m = [0.; 16];
        for i in 0..4 {
            m[4 * i + (i ^ 1)] = 1.;
        }
        let plan = |g: &[Gate]| WeightedResponsePlan::new(2, 3, g, &addresses, &m, 10).unwrap();
        assert_eq!(plan(&gates).components().count(), 2);
        gates.push(Gate::Rotate {
            string: vec![(0, Pauli::Y), (1, Pauli::Z)],
            slot: 2,
            scale: 0.7,
        });
        let fused = plan(&gates);
        assert_eq!(fused.components().count(), 1);
        let reference = ResponsePlan::new(2, 3, &gates, &[(0, Pauli::X)]).unwrap();
        for t in [0., 0.9] {
            let p = [-0.4, 0.7, t];
            let (v, g) = fused.evaluate(&p).unwrap();
            let (r, h) = reference.evaluate(&p).unwrap();
            assert!((v - r).abs() < 1e-12);
            assert!(h[2].abs() > 0.01);
            for (x, y) in g.iter().zip(h) {
                assert!((x - y).abs() < 1e-12)
            }
        }
    }
    #[test]
    fn sparse_addresses_do_not_condition_the_result() {
        let plan =
            WeightedResponsePlan::new(2, 1, &[rot(0, 0), Gate::H(1)], &[1], &[2.], 1).unwrap();
        let t = 0.6f64;
        let (v, g) = plan.evaluate(&[t]).unwrap();
        assert!((v - (t / 2.).sin().powi(2)).abs() < 1e-14);
        assert!((g[0] - 0.5 * t.sin()).abs() < 1e-14);
        assert!(plan.evaluate(&[]).is_err());
        assert!(plan.evaluate(&[f64::NAN]).is_err());
    }
    #[test]
    fn declines_invalid_or_excessive_plans() {
        let test = |g: &[Gate], a: &[u64], max| {
            WeightedResponsePlan::new(5, 1, g, a, &vec![0.; a.len() * a.len()], max)
        };
        for g in [
            vec![Gate::S(0)],
            vec![Gate::Cx(1, 1)],
            vec![rot(5, 0)],
            vec![rot(0, 1)],
        ] {
            assert!(test(&g, &[0], 1).is_err());
        }
        assert!(test(&[], &[0, 0], 10).is_err());
        assert!(test(&[], &[32], 1).is_err());
        assert!(WeightedResponsePlan::new(1, 1, &[rot(0, 0)], &[0, 1], &[1.; 4], 2).is_err());
        assert!(test(&[], &[0, 1], 3).is_ok());
        let top = WeightedResponsePlan::new(64, 0, &[Gate::X(63)], &[1 << 63], &[1.], 1).unwrap();
        assert_eq!(top.evaluate(&[]).unwrap().0, 1.);
    }

    #[test]
    fn rectangular_contraction_matches_portable() {
        let xs = |n: usize| (0..n).map(|i| (i as f64 * 0.135).sin()).collect::<Vec<_>>();
        let (a, b, c) = (xs(67), xs(73), xs(67 * 73));
        let (mut l, mut r) = (a.clone(), b.clone());
        let (mut x, mut y) = (a.clone(), b.clone());
        portable(&c, &a, &b, &mut l, &mut r);
        contract(&c, &a, &b, &mut x, &mut y);
        for (a, b) in l.iter().chain(&r).zip(x.iter().chain(&y)) {
            assert!((a - b).abs() < 1e-12)
        }
    }
    #[test]
    fn independent_schedule_and_shared_control() {
        let gates = [
            rot(0, 0),
            rot(1, 1),
            Gate::Cz(0, 1),
            rot(2, 2),
            Gate::Rotate {
                string: vec![(0, Pauli::Z), (2, Pauli::Y)],
                slot: 0,
                scale: -0.3,
            },
        ];
        let (body, tail) = split(&gates);
        assert_eq!(body.len(), 4);
        assert!(matches!(tail.as_slice(), [Gate::Cz(0, 1)]));
        let addresses: Vec<_> = (0..8).collect();
        let mut m = vec![0.; 64];
        for i in 0..8 {
            m[i * 8 + (i ^ 1)] = 1.;
        }
        let plan = WeightedResponsePlan::new(3, 3, &gates, &addresses, &m, 30).unwrap();
        assert_eq!(plan.components().count(), 2);
        let reference = ResponsePlan::new(3, 3, &gates, &[(0, Pauli::X)]).unwrap();
        let p = [0.7, -1.3, 1.4];
        let (v, g) = plan.evaluate(&p).unwrap();
        let (r, h) = reference.evaluate(&p).unwrap();
        assert!((v - r).abs() < 1e-12);
        for (a, b) in g.iter().zip(h) {
            assert!((a - b).abs() < 1e-12)
        }
    }
    #[test]
    fn sparse_domain_preserves_original_admission() {
        let gates = [rot(0, 0), rot(1, 1), Gate::Cz(0, 1), rot(2, 2)];
        let plan =
            |cap| WeightedResponsePlan::new(3, 3, &gates, &[0, 3], &[0., 1., 1., 0.], cap).unwrap();
        let (small, large) = (plan(3), plan(9));
        assert_eq!(small.coefficients(), 3);
        assert_eq!(large.coefficients(), 9);
        let p = [0.8, 1.3, -0.7];
        let (v, g) = small.evaluate(&p).unwrap();
        let (r, h) = large.evaluate(&p).unwrap();
        assert!((v - r).abs() < 1e-12);
        for (a, b) in g.iter().zip(h) {
            assert!((a - b).abs() < 1e-12)
        }
    }
    #[test]
    fn permuting_gates_preserves_observables_and_derivatives() {
        let mut seed = 311u64;
        let mut pick = |n| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as usize % n
        };
        for _ in 0..100 {
            let mut gates = Vec::new();
            for _ in 0..14 {
                let a = pick(4);
                let b = (a + 1 + pick(3)) % 4;
                gates.push(match pick(9) {
                    0 => Gate::X(a),
                    1 => Gate::Z(a),
                    2 => Gate::Cx(a, b),
                    3 => Gate::Cz(a, b),
                    4 => Gate::Swap(a, b),
                    5 => Gate::H(a),
                    6 => rot(a, pick(3)),
                    t => Gate::Rotate {
                        string: vec![(a, Pauli::Y), (b, if t == 7 { Pauli::X } else { Pauli::Z })],
                        slot: pick(3),
                        scale: 0.8,
                    },
                });
            }
            let (body, tail) = split(&gates);
            let prep = [rot(0, 0), rot(1, 1), rot(2, 2), Gate::H(3), Gate::Cx(3, 0)];
            let make = |rest: Vec<&Gate>| prep.iter().chain(rest).cloned().collect::<Vec<_>>();
            let a = make(gates.iter().collect());
            let b = make(body.into_iter().chain(tail).collect());
            for o in [
                &[(0, Pauli::X), (3, Pauli::Z)][..],
                &[(1, Pauli::Y), (2, Pauli::Y)],
                &[(0, Pauli::Z)],
                &[(2, Pauli::X)],
            ] {
                let eval = |g: &[Gate]| {
                    ResponsePlan::new(4, 3, g, o)
                        .unwrap()
                        .evaluate(&[0.47, -0.93, 1.82])
                        .unwrap()
                };
                let (v, g) = eval(&a);
                let (r, h) = eval(&b);
                assert!((v - r).abs() < 1e-12);
                for (x, y) in g.iter().zip(h) {
                    assert!((x - y).abs() < 1e-12)
                }
            }
        }
    }
}
