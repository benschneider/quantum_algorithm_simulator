//! Hierarchical editor columns for the complete FCIDUMP programs. A controlled
//! power references the same primitive stream as the external recipe compiler.
use crate::{
    circuit::{Circuit, CircuitData, CircuitSection, QubitRole},
    types::{ControlledEvolution, Gate, Operation},
};
use serde::Deserialize;
use std::{collections::HashSet, sync::LazyLock};

pub(super) const NAMES: [&str; 3] = [
    "ruthenium_ii_full.qpe.json",
    "ruthenium_ii_iii_full.qpe.json",
    "ruthenium_barrier_full.qpe.json",
];

#[derive(Deserialize)]
struct Recipe {
    geometry: String,
    plan: Plan,
    stages: Vec<Stage>,
}

#[derive(Deserialize)]
struct Plan {
    bits: usize,
    orbitals: usize,
    electrons: usize,
    ms2: isize,
    slices: u64,
    time: f64,
    constant: f64,
}

#[derive(Deserialize)]
#[serde(tag = "operation", rename_all = "snake_case")]
enum Stage {
    PrepareReference,
    PrepareClock,
    ControlledEvolution { control: u32, sweeps: u64 },
    InverseQft,
    MeasureClock,
}

#[derive(Deserialize)]
struct Pair {
    components: [Component; 2],
}

#[derive(Deserialize)]
struct Component {
    file: String,
    sha256: String,
    wire_offset: usize,
}

static PAIR: LazyLock<Pair> = LazyLock::new(|| {
    serde_json::from_str(include_str!(
        "catalyst_data/ruthenium_barrier_full.qpe.json"
    ))
    .unwrap()
});
static RECIPES: LazyLock<[Recipe; 2]> = LazyLock::new(|| {
    [
        include_str!("catalyst_data/ruthenium_ii_full.qpe.json"),
        include_str!("catalyst_data/ruthenium_ii_iii_full.qpe.json"),
    ]
    .map(|s| serde_json::from_str(s).unwrap())
});

// Primitive counts for one complete sweep, including all symmetry images.
// Reproduce with examples/catalyst-energy/count_gates.py.
const SWEEP_GATES: [u64; 2] = [37_667_140_612, 47_352_660_888];

// Both shipped primitive templates contain at least this many gates after preparation.
const OPENING_GATES: usize = 48;

static PRIMITIVE_PREFIXES: LazyLock<[Vec<Operation>; 2]> = LazyLock::new(|| {
    [
        (
            include_str!("../../circuits/ruthenium_ii_full_prefix.json"),
            include_str!("catalyst_data/ruthenium_ii_continuation.json"),
        ),
        (
            include_str!("../../circuits/ruthenium_ii_iii_full_prefix.json"),
            include_str!("catalyst_data/ruthenium_ii_iii_continuation.json"),
        ),
    ]
    .map(|(initial, continuation)| {
        let opening = serde_json::from_str::<CircuitData>(initial).unwrap();
        let next = serde_json::from_str::<Vec<Operation>>(continuation).unwrap();
        opening
            .steps
            .into_iter()
            .skip(2)
            .flatten()
            .take(OPENING_GATES)
            .chain(next)
            .collect()
    })
});

impl ControlledEvolution {
    fn branch(&self) -> Option<usize> {
        let index = PAIR
            .components
            .iter()
            .position(|c| c.file == self.descriptor && c.sha256 == self.descriptor_sha256)?;
        let p = &RECIPES[index].plan;
        (self.control_bit < p.bits as u32
            && self.sweeps == p.slices.checked_shl(self.control_bit)?
            && self.skip_primitives < u128::from(self.sweeps) * u128::from(SWEEP_GATES[index]))
        .then_some(index)
    }

    /// Primitive gates emitted by the pinned compiler for the remaining suffix of this power.
    pub fn primitive_gates(&self) -> Option<u128> {
        Some(
            u128::from(self.sweeps) * u128::from(SWEEP_GATES[self.branch()?])
                - self.skip_primitives,
        )
    }
}

impl Operation {
    /// Move up to `limit` bundled primitive gates out of this power, in order.
    /// The returned gates act on the current operand wires. After them, this
    /// operation continues exactly where they ended. An empty range means the
    /// bundled prefix is exhausted.
    pub fn expand_evolution_prefix(&mut self, limit: usize) -> Option<Vec<Operation>> {
        let evolution = self.evolution.as_deref()?;
        let branch = evolution.branch()?;
        let prefix = &PRIMITIVE_PREFIXES[branch];
        let start = usize::try_from(evolution.skip_primitives)
            .unwrap_or(usize::MAX)
            .min(prefix.len());
        let end = start.saturating_add(limit).min(prefix.len());
        let mut gates = prefix[start..end].to_vec();
        // The bundled primitives were compiled for clock bit zero.
        self.remap_from_clock(&mut gates, 0).ok()?;
        self.evolution.as_deref_mut()?.skip_primitives += gates.len() as u128;
        Some(gates)
    }

    /// Map compiled gates for this power from the recipe's wire numbering to
    /// the operation's current (possibly relocated or edited) operand order.
    pub fn remap_evolution_primitives(&self, gates: &mut [Operation]) -> Result<(), String> {
        let evolution = self
            .evolution
            .as_ref()
            .ok_or("Expected a molecular evolution gate.")?;
        self.remap_from_clock(gates, evolution.control_bit)
    }

    fn remap_from_clock(&self, gates: &mut [Operation], source_clock: u32) -> Result<(), String> {
        if !self.has_valid_controlled_evolution() {
            return Err("Invalid molecular evolution operation.".into());
        }
        let branch = self.evolution.as_ref().unwrap().branch().unwrap();
        let first_data = RECIPES[branch].plan.bits;
        for gate in gates.iter() {
            let (arity, parameters) = match gate.id {
                Gate::H => (1, 0),
                Gate::ZPow => (1, 1),
                Gate::CX => (2, 0),
                Gate::CZPow => (2, 1),
                _ => return Err(format!("Unexpected molecular primitive {:?}.", gate.id)),
            };
            if gate.qubits.len() != arity
                || (arity == 2 && gate.qubits[0] == gate.qubits[1])
                || gate.params.len() != parameters
                || gate.params.iter().any(|crate::types::Param::Scalar(t)| !t.is_finite())
                || gate.matrix.is_some()
                || gate.evolution.is_some()
            {
                return Err(format!("Invalid operands or parameters for molecular primitive {:?}.", gate.id));
            }
        }
        for wire in gates.iter_mut().flat_map(|op| &mut op.qubits) {
            let slot = if *wire == source_clock {
                0
            } else {
                (*wire as usize)
                    .checked_sub(first_data)
                    .map(|orbital| 1 + orbital)
                    .ok_or("Unexpected phase-clock wire in primitive gate.")?
            };
            *wire = *self
                .qubits
                .get(slot)
                .ok_or("Invalid orbital wire in primitive gate.")?;
        }
        Ok(())
    }

    /// Verify the descriptor and operand signature before treating this as a known unitary.
    pub fn has_valid_controlled_evolution(&self) -> bool {
        let Some(branch) = self
            .evolution
            .as_deref()
            .and_then(ControlledEvolution::branch)
        else {
            return false;
        };
        self.id == Gate::Custom
            && self.matrix.is_none()
            && self.params.is_empty()
            && self.qubits.len() == 1 + RECIPES[branch].plan.orbitals * 2
            && self.qubits.iter().collect::<HashSet<_>>().len() == self.qubits.len()
    }
}

fn section(start: usize, end: usize, label: &str, description: &str) -> CircuitSection {
    CircuitSection {
        start,
        end,
        label: label.into(),
        description: description.into(),
        automatic: false,
    }
}

fn branch(index: usize, offset: usize, c: &mut Circuit) -> String {
    let recipe = &RECIPES[index];
    let p = &recipe.plan;
    let component = &PAIR.components[index];
    let first_data = offset + p.bits;
    let end = first_data + p.orbitals * 2;
    c.qubit_roles[offset..first_data].fill(Some(QubitRole::Ancilla));
    c.qubit_roles[first_data..end].fill(Some(QubitRole::Data));
    let mut columns = Vec::new();
    for stage in &recipe.stages {
        match *stage {
            Stage::PrepareReference => {
                let spin_up = (p.electrons as isize + p.ms2) as usize / 2;
                columns.push(
                    [spin_up, p.electrons - spin_up]
                        .into_iter()
                        .enumerate()
                        .flat_map(|(spin, n)| {
                            (0..n).map(move |i| {
                                Operation::new(
                                    Gate::X,
                                    vec![(first_data + spin * p.orbitals + i) as u32],
                                    vec![],
                                )
                            })
                        })
                        .collect(),
                );
            }
            Stage::PrepareClock => columns.push(
                (offset..first_data)
                    .map(|i| Operation::new(Gate::H, vec![i as u32], vec![]))
                    .collect(),
            ),
            Stage::ControlledEvolution { control, sweeps } => {
                let mut wires = vec![offset as u32 + control];
                wires.extend((first_data..end).map(|i| i as u32));
                let mut op = Operation::new(Gate::Custom, wires, vec![]);
                op.name = Some(format!("U^(2^{control}) · {}", recipe.geometry));
                op.evolution = Some(Box::new(ControlledEvolution {
                    descriptor: component.file.clone(),
                    descriptor_sha256: component.sha256.clone(),
                    control_bit: control,
                    sweeps,
                    skip_primitives: 0,
                }));
                if control == 0 {
                    let prefix = op.expand_evolution_prefix(OPENING_GATES).unwrap();
                    assert_eq!(prefix.len(), OPENING_GATES);
                    columns.extend(prefix.into_iter().map(|gate| vec![gate]));
                    op.name = Some(format!("Remaining evolution · {}", recipe.geometry));
                }
                columns.push(vec![op]);
            }
            Stage::InverseQft => {
                let mut qft = super::inverse_counting_qft(p.bits);
                for q in qft.iter_mut().flatten().flat_map(|op| &mut op.qubits) {
                    *q += offset as u32;
                }
                columns.extend(qft);
            }
            Stage::MeasureClock => {} // The editor reads the clock wires by role.
        }
    }
    if c.steps.is_empty() {
        c.steps = columns;
    } else {
        assert_eq!(c.steps.len(), columns.len());
        for (col, other) in c.steps.iter_mut().zip(columns) {
            col.extend(other);
        }
    }
    format!(
        "{} uses q{}–q{} (q{} is least significant). E = {} + 2π × signed(clock) / (2^{} × {}) Ha.",
        recipe.geometry,
        offset,
        first_data - 1,
        offset,
        p.constant,
        p.bits,
        p.time
    )
}

pub(super) fn json(name: &str) -> Option<String> {
    let selection = NAMES.iter().position(|n| *n == name)?;
    let indices: &[usize] = match selection {
        0 => &[0],
        1 => &[1],
        _ => &[0, 1],
    };
    let width = indices
        .iter()
        .map(|&i| RECIPES[i].plan.bits + 2 * RECIPES[i].plan.orbitals)
        .sum();
    let mut c = Circuit::new(width);
    let mut decoding = Vec::new();
    for &i in indices {
        let offset = if indices.len() == 2 {
            PAIR.components[i].wire_offset
        } else {
            0
        };
        decoding.push(branch(i, offset, &mut c));
    }
    let last_power = 2 + OPENING_GATES + RECIPES[indices[0]].plan.bits;
    c.sections.push(section(
        1,
        1,
        "Prepare reference determinant",
        "X fills the occupied spin orbitals. Each data wire represents one spin orbital. The remaining wires are phase clocks.",
    ));
    let clocks = if indices.len() == 2 {
        "II uses q0–q27 and II–III uses q152–q179."
    } else {
        "The clock occupies q0–q27."
    };
    c.sections.push(section(
        2,
        2,
        "Prepare phase clock",
        &format!("{clocks} H prepares the phase readout register. Ancilla labels mark clock wires. This logical circuit has no syndrome or scratch wires."),
    ));
    c.sections.push(section(3, 8, "Clock and orbital phases",
        "ZPow turns the phase of the clock’s 1 branch. CZPow adds an orbital-dependent phase when the clock and the orbital wire both read 1."));
    c.sections.push(section(9, 11, "Parity phase",
        "CX stores the two orbital occupations’ parity on its target. CZPow adds a phase when the clock and target are 1. The second CX restores the target."));
    c.sections.push(section(12, 2 + OPENING_GATES, "Molecular evolution · primitive gates",
        "H and quarter turns change the orbital basis. CX gathers or restores parity for each controlled phase rotation."));
    c.sections.push(section(3 + OPENING_GATES, last_power, "Remaining molecular evolution",
        "Each block continues from its stored position in the molecular gate sequence. Successive clock wires control twice the evolution time."));
    if indices.len() == 2 {
        decoding.push(
            "Subtract the II energy from the II–III energy for the selected eigenstates.".into(),
        );
    }
    c.sections.push(section(
        last_power + 1,
        c.steps.len(),
        "Inverse QFT and clock readout",
        &decoding.join(" "),
    ));
    Some(serde_json::to_string(&CircuitData::from(c)).expect("serializable circuit"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuits::{get_circuit_names, load_template};

    #[test]
    fn evolution_windows_only_admit_native_phase_rotation_primitives() {
        let c = load_template("ruthenium_ii_full.qpe").unwrap();
        let power = &c.steps[50][0];
        for gate in [
            Operation::new(Gate::Custom, vec![0], vec![]),
            Operation::new(Gate::CX, vec![28, 28], vec![]),
            Operation::new(Gate::ZPow, vec![0], vec![f32::NAN]),
        ] {
            assert!(power.remap_evolution_primitives(&mut [gate]).is_err());
        }
    }

    #[test]
    fn complete_programs_round_trip_and_stop_at_first_power() {
        for (index, name) in NAMES.iter().enumerate() {
            assert!(get_circuit_names().iter().any(|n| n == name));
            let c = load_template(name.strip_suffix(".json").unwrap()).unwrap();
            assert_eq!(c.num_qubits, [152, 158, 310][index]);
            assert_eq!(c.steps.len(), 86 + OPENING_GATES);
            assert!(c
                .steps
                .iter()
                .flatten()
                .flat_map(|op| &op.qubits)
                .all(|&q| (q as usize) < c.num_qubits));
            assert_eq!(c.steps[0].len(), [70, 74, 144][index]);
            let branches = if index == 2 { 2 } else { 1 };
            assert_eq!(c.steps[1].len(), 28 * branches);
            let first_block = 2 + OPENING_GATES;
            assert_eq!(
                c.steps[first_block + 28..].iter().flatten().count(),
                420 * branches
            );
            assert_eq!(
                c.qubit_roles
                    .iter()
                    .filter(|r| **r == Some(QubitRole::Ancilla))
                    .count(),
                28 * branches
            );
            for (step, ops) in c.steps[2..first_block].iter().enumerate() {
                assert_eq!(ops.len(), branches);
                for (j, op) in ops.iter().enumerate() {
                    let index = if branches == 2 { j } else { index };
                    let offset = if j == 1 { 152 } else { 0 };
                    let reference = &PRIMITIVE_PREFIXES[index][step];
                    assert_eq!(op.id, reference.id);
                    assert_eq!(op.params, reference.params);
                    assert!(op
                        .qubits
                        .iter()
                        .copied()
                        .eq(reference.qubits.iter().map(|q| q + offset)));
                }
            }
            for (bit, ops) in c.steps[first_block..first_block + 28].iter().enumerate() {
                assert_eq!(ops.len(), branches);
                for (j, op) in ops.iter().enumerate() {
                    assert!(op.has_valid_controlled_evolution());
                    let evolution = op.evolution.as_ref().unwrap();
                    assert_eq!(evolution.control_bit, bit as u32);
                    let branch = if index == 2 { j } else { index };
                    let offset = if j == 1 { 152 } else { 0 };
                    assert_eq!(op.qubits[0], offset + bit as u32);
                    assert!(op.qubits[1..]
                        .iter()
                        .copied()
                        .eq(offset + 28..offset + 28 + (RECIPES[branch].plan.orbitals * 2) as u32));
                    assert_eq!(
                        evolution.primitive_gates(),
                        Some(
                            u128::from(SWEEP_GATES[branch])
                                * u128::from(RECIPES[branch].plan.slices)
                                * (1u128 << bit)
                                - if bit == 0 { OPENING_GATES as u128 } else { 0 }
                        )
                    );
                }
            }
            assert!(c.run_compact_prefix(first_block).is_ok());
            assert_eq!(
                c.run_compact_prefix(first_block + 1).err().unwrap().step,
                first_block
            );
            let full = c.run(&Default::default());
            assert_eq!(full.diagnostics[0].step, first_block);
            assert!(full.final_state_vector.is_none());
        }
    }

    #[test]
    fn expanding_a_rewired_power_pages_the_same_primitives_in_order() {
        let c: CircuitData = serde_json::from_str(&json(NAMES[2]).unwrap()).unwrap();
        let mut whole = c.steps[3 + OPENING_GATES][1].clone(); // TS, second clock.
        whole.qubits.swap(1, 10);
        let mut paged = whole.clone();
        let reference = whole.expand_evolution_prefix(usize::MAX).unwrap();
        let mut chunks = paged.expand_evolution_prefix(7).unwrap();
        chunks.extend(paged.expand_evolution_prefix(usize::MAX).unwrap());
        assert_eq!(
            serde_json::to_string(&reference).unwrap(),
            serde_json::to_string(&chunks).unwrap()
        );
        assert!(paged.expand_evolution_prefix(1).unwrap().is_empty());
        assert_eq!(whole.evolution, paged.evolution);
        assert_eq!(reference[0].qubits.as_slice(), &[153]);
        assert_eq!(reference[2].qubits.as_slice(), &[153, 189]);
        let mut native = vec![Operation::new(Gate::CZPow, vec![1, 28], vec![0.25])];
        whole.remap_evolution_primitives(&mut native).unwrap();
        assert_eq!(native[0].qubits, reference[2].qubits);
        let mut wrong_control = vec![Operation::new(Gate::H, vec![0], vec![])];
        assert!(whole
            .remap_evolution_primitives(&mut wrong_control)
            .is_err());
    }

    #[test]
    fn saved_whole_powers_and_large_resume_offsets_round_trip() {
        let c: CircuitData = serde_json::from_str(&json(NAMES[0]).unwrap()).unwrap();
        let mut power = c.steps[2 + OPENING_GATES + 27][0].clone();
        let original = power.evolution.as_ref().unwrap().primitive_gates().unwrap();
        let mut legacy = serde_json::to_value(&power).unwrap();
        legacy["evolution"]
            .as_object_mut()
            .unwrap()
            .remove("skip_primitives");
        let restored: Operation = serde_json::from_value(legacy).unwrap();
        assert_eq!(restored.evolution, power.evolution);

        power.evolution.as_mut().unwrap().skip_primitives = original - 1;
        let mut restored: Operation =
            serde_json::from_str(&serde_json::to_string(&power).unwrap()).unwrap();
        assert_eq!(
            restored.evolution.as_ref().unwrap().primitive_gates(),
            Some(1)
        );
        assert!(restored.expand_evolution_prefix(48).unwrap().is_empty());
        restored.evolution.as_mut().unwrap().skip_primitives += 1;
        assert!(!restored.has_valid_controlled_evolution());
    }

    #[test]
    fn imported_unknown_or_overridden_powers_are_rejected() {
        let source: CircuitData = serde_json::from_str(&json(NAMES[0]).unwrap()).unwrap();
        for edit in 0..5 {
            let mut data = source.clone();
            let op = &mut data.steps[2 + OPENING_GATES][0];
            match edit {
                0 => op.evolution.as_mut().unwrap().descriptor_sha256.clear(),
                1 => op.evolution.as_mut().unwrap().sweeps += 1,
                2 => op.qubits[1] = op.qubits[0],
                3 => op.evolution.as_mut().unwrap().skip_primitives = u128::MAX,
                _ => op.id = Gate::X,
            }
            assert!(Circuit::new(1).update_from_data(data).is_err());
        }
    }
}
