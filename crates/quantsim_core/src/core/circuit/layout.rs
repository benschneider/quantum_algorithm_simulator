use serde::{Deserialize, Serialize};
use std::collections::HashSet;

pub use crate::core::paired_site::Pauli as CheckBasis;

/// A diagram annotation for a same-basis Pauli check on the listed wires.
/// Both ends of the one-based gate-column interval are included.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CheckRegion {
    pub basis: CheckBasis,
    pub wires: Vec<usize>,
    pub start: usize,
    pub end: usize,
}

/// Physical sites in wire order and undirected connections between wire indices.
/// These annotations describe the drawing independently of the simulated gates.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct QubitLayout {
    pub positions: Vec<[i64; 2]>,
    #[serde(default)]
    pub links: Vec<[usize; 2]>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub check_regions: Vec<CheckRegion>,
}

impl QubitLayout {
    /// Sites in wire order, with no assumed physical connections.
    pub fn wire_order(count: usize) -> Self {
        Self {
            positions: (0..count).map(|wire| [wire as i64, 0]).collect(),
            ..Self::default()
        }
    }

    pub fn line(count: usize) -> Self {
        Self {
            links: (1..count).map(|wire| [wire - 1, wire]).collect(),
            ..Self::wire_order(count)
        }
    }

    pub fn grid(count: usize) -> Self {
        let columns = count.saturating_sub(1).isqrt() + 1;
        let mut positions = Vec::with_capacity(count);
        let mut links = Vec::new();
        for wire in 0..count {
            let column = wire % columns;
            positions.push([column as i64, (wire / columns) as i64]);
            if column > 0 {
                links.push([wire - 1, wire]);
            }
            if wire >= columns {
                links.push([wire - columns, wire]);
            }
        }
        Self {
            positions,
            links,
            ..Self::default()
        }
    }

    pub fn ring(count: usize) -> Self {
        if count < 3 {
            return Self::line(count);
        }
        // A radius proportional to the number of sites keeps them distinct on
        // the integer lattice as more qubits are added around the circle.
        let radius = count as f64;
        let positions = (0..count)
            .map(|wire| {
                let angle = std::f64::consts::TAU * wire as f64 / count as f64;
                [
                    (radius * angle.sin()).round() as i64,
                    (-radius * angle.cos()).round() as i64,
                ]
            })
            .collect();
        let links = (0..count).map(|wire| [wire, (wire + 1) % count]).collect();
        Self {
            positions,
            links,
            ..Self::default()
        }
    }

    pub fn validate(&self, count: usize) -> Result<(), String> {
        self.validate_for_circuit(count, usize::MAX)
    }

    pub fn validate_for_circuit(&self, count: usize, steps: usize) -> Result<(), String> {
        if self.positions.len() != count {
            return Err(format!(
                "Qubit layout needs one position per wire. Expected {count}, found {}.",
                self.positions.len()
            ));
        }
        let mut occupied = HashSet::new();
        for &[x, y] in &self.positions {
            if !occupied.insert([x, y]) {
                return Err(format!("Two qubit layout sites occupy ({x}, {y})."));
            }
        }
        let mut connected = HashSet::new();
        for &[a, b] in &self.links {
            if a >= count || b >= count {
                return Err(format!(
                    "Qubit layout link q{a}–q{b} is outside the register."
                ));
            }
            if a == b {
                return Err(format!(
                    "Qubit layout link q{a}–q{b} connects a site to itself."
                ));
            }
            if !connected.insert([a.min(b), a.max(b)]) {
                return Err(format!(
                    "Qubit layout link q{a}–q{b} appears more than once."
                ));
            }
        }
        for region in &self.check_regions {
            if region.start == 0 || region.start > region.end || region.end > steps {
                return Err(format!(
                    "Invalid check region steps {}–{}.",
                    region.start, region.end
                ));
            }
            if region.wires.is_empty() {
                return Err("A check region needs at least one wire.".into());
            }
            let mut seen = HashSet::new();
            for &wire in &region.wires {
                if wire >= count || !seen.insert(wire) {
                    return Err(format!(
                        "Check region wire q{wire} is outside the register or repeated."
                    ));
                }
            }
        }
        Ok(())
    }

    /// Keeps surviving sites and links. Added wires occupy free sites with no links.
    pub fn resize(&mut self, count: usize) {
        if count <= self.positions.len() {
            self.positions.truncate(count);
            self.links.retain(|&[a, b]| a < count && b < count);
            self.check_regions
                .retain(|r| r.wires.iter().all(|&q| q < count));
            return;
        }
        let occupied: HashSet<_> = self.positions.iter().copied().collect();
        let free_sites = (0..=i64::MAX)
            .map(|x| [x, 0])
            .filter(|position| !occupied.contains(position));
        self.positions
            .extend(free_sites.take(count - self.positions.len()));
    }

    /// Shorten or remove annotations whose gate columns have been removed.
    pub fn trim_check_regions(&mut self, steps: usize) {
        self.check_regions.retain_mut(|region| {
            region.end = region.end.min(steps);
            region.start <= region.end
        });
    }

    /// Leave newly inserted gates outside any previously authored check.
    pub fn insert_columns(&mut self, after: usize, count: usize) {
        if count == 0 {
            return;
        }
        let mut tails = Vec::new();
        for region in &mut self.check_regions {
            if region.start > after {
                region.start += count;
                region.end += count;
            } else if region.end > after {
                let mut tail = region.clone();
                tail.start = after + count + 1;
                tail.end += count;
                tails.push(tail);
                region.end = after;
            }
        }
        self.check_regions.extend(tails);
    }
}

#[cfg(test)]
mod tests {
    use super::QubitLayout;
    use crate::circuit::{Circuit, CircuitData, RunOptions};
    use crate::CircuitBuilder;
    use serde_json::json;

    #[test]
    fn presets_have_unique_sites_and_only_their_neighbor_links() {
        for count in 0..=21 {
            for layout in [
                QubitLayout::line(count),
                QubitLayout::grid(count),
                QubitLayout::ring(count),
            ] {
                layout.validate(count).unwrap();
            }
        }
        assert_eq!(QubitLayout::line(3).links, [[0, 1], [1, 2]]);
        assert_eq!(QubitLayout::ring(4).links, [[0, 1], [1, 2], [2, 3], [3, 0]]);
        let grid = QubitLayout::grid(5);
        assert_eq!(grid.positions, [[0, 0], [1, 0], [2, 0], [0, 1], [1, 1]]);
        assert_eq!(grid.links, [[0, 1], [1, 2], [0, 3], [3, 4], [1, 4]]);
    }

    #[test]
    fn wide_presets_and_added_sites_keep_distinct_coordinates() {
        let count = 65_537;
        let mut line = QubitLayout::line(count);
        line.validate(count).unwrap();
        assert_eq!(line.positions[count - 1], [65_536, 0]);
        line.resize(count + 2);
        assert_eq!(&line.positions[count..], &[[65_537, 0], [65_538, 0]]);
        QubitLayout::ring(count).validate(count).unwrap();
    }

    #[test]
    fn layout_round_trips_and_does_not_restrict_gates() {
        let mut builder = CircuitBuilder::new(2);
        builder.h(0).next_step().cx(0, 1);
        let mut circuit = builder.build();
        let options = RunOptions::default();
        let expected = circuit.run(&options).final_state_vector.unwrap();
        let layout = QubitLayout {
            positions: vec![[-1, 2], [4, 7]],
            ..QubitLayout::default()
        };
        circuit.layout = Some(layout.clone());
        let saved = serde_json::to_value(CircuitData::from(circuit)).unwrap();
        assert_eq!(
            saved["layout"],
            json!({"positions":[[-1,2],[4,7]],"links":[]})
        );
        let mut circuit = Circuit::new(1);
        circuit
            .update_from_data(serde_json::from_value(saved).unwrap())
            .unwrap();
        assert_eq!(circuit.layout, Some(layout));
        assert_eq!(circuit.run(&options).final_state_vector.unwrap(), expected);
        let legacy = serde_json::from_value(json!({"num_qubits":1,"steps":[]})).unwrap();
        circuit.update_from_data(legacy).unwrap();
        assert_eq!(circuit.layout, None);
        assert!(serde_json::to_value(CircuitData::from(circuit))
            .unwrap()
            .get("layout")
            .is_none());
    }

    #[test]
    fn invalid_layout_import_preserves_the_existing_circuit() {
        let mut circuit = Circuit::new(1);
        circuit.layout = Some(QubitLayout::line(1));
        for invalid in [
            json!({"positions":[[0,0]]}),
            json!({"positions":[[0,0],[0,0]]}),
            json!({"positions":[[0,0],[0,1]],"links":[[0,2]]}),
            json!({"positions":[[0,0],[0,1]],"links":[[1,1]]}),
            json!({"positions":[[0,0],[0,1]],"links":[[0,1],[1,0]]}),
        ] {
            let data =
                serde_json::from_value(json!({"num_qubits":2,"steps":[[]],"layout":invalid}))
                    .unwrap();
            assert!(circuit.update_from_data(data).is_err());
            assert_eq!(circuit.num_qubits, 1);
            assert_eq!(circuit.layout, Some(QubitLayout::line(1)));
            assert!(circuit.steps.is_empty());
        }
    }

    #[test]
    fn check_regions_round_trip_and_follow_their_wires_and_columns() {
        let regions = json!([
            {"basis":"Y","wires":[0,1],"start":1,"end":3},
            {"basis":"Z","wires":[2],"start":3,"end":3}
        ]);
        let data = json!({"num_qubits":3,"steps":[[],[],[]],
            "layout":{"positions":[[0,0],[1,0],[2,0]],"check_regions":regions}});
        let mut circuit = Circuit::new(1);
        circuit
            .update_from_data(serde_json::from_value(data).unwrap())
            .unwrap();
        let saved = serde_json::to_value(CircuitData::from(circuit.clone())).unwrap();
        assert_eq!(saved["layout"]["check_regions"], regions);

        let added = circuit.insert_qft(1, 0, 2).unwrap();
        let layout = circuit.layout.as_mut().unwrap();
        let active = |step| {
            layout
                .check_regions
                .iter()
                .filter(|r| r.start <= step && step <= r.end)
                .count()
        };
        assert_eq!(active(1), 1);
        assert!((2..=1 + added).all(|s| active(s) == 0));
        assert_eq!(active(added + 3), 2);
        layout.resize(2);
        layout.trim_check_regions(added + 2);
        assert_eq!(layout.check_regions.len(), 2);
        assert!(layout
            .check_regions
            .iter()
            .all(|r| r.wires == [0, 1] && r.end <= added + 2));
        layout.trim_check_regions(0);
        assert!(layout.check_regions.is_empty());
    }

    #[test]
    fn invalid_check_regions_leave_the_loaded_circuit_intact() {
        let mut circuit = Circuit::new(1);
        for (wires, start, end) in [
            (vec![], 1, 1),
            (vec![1, 1], 1, 1),
            (vec![2], 1, 1),
            (vec![0], 0, 1),
            (vec![0], 2, 1),
            (vec![0], 1, 2),
        ] {
            let data = json!({"num_qubits":2,"steps":[[]],"layout":{"positions":[[0,0],[1,0]],
                "check_regions":[{"basis":"X","wires":wires,"start":start,"end":end}]}});
            assert!(circuit
                .update_from_data(serde_json::from_value(data).unwrap())
                .is_err());
            assert_eq!(circuit.num_qubits, 1);
        }
    }

    #[test]
    fn resizing_retains_wire_identity_and_adds_unconnected_sites() {
        let mut layout = QubitLayout {
            positions: vec![[1, 0], [i64::MAX, 0], [-1, 0]],
            links: vec![[0, 1], [1, 2]],
            ..QubitLayout::default()
        };
        layout.resize(2);
        assert_eq!(layout.positions, [[1, 0], [i64::MAX, 0]]);
        assert_eq!(layout.links, [[0, 1]]);
        layout.resize(4);
        assert_eq!(layout.positions, [[1, 0], [i64::MAX, 0], [0, 0], [2, 0]]);
        assert_eq!(layout.links, [[0, 1]]);
        layout.validate(4).unwrap();
    }
}
