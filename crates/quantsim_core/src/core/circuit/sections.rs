use super::{Circuit, CircuitData, Operation};
use serde::{Deserialize, Serialize};

/// A simulation-neutral annotation spanning inclusive, one-based gate columns.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CircuitSection {
    /// The editor can refresh this annotation from the gates on the next run.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub automatic: bool,
    pub start: usize,
    pub end: usize,
    pub label: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub description: String,
}

impl CircuitSection {
    fn validate(&self, num_steps: usize) -> Result<(), String> {
        if self.label.trim().is_empty() {
            return Err("Enter a label for the section.".into());
        }
        if self.start == 0 || self.start > self.end || self.end > num_steps {
            return Err(format!(
                "Section steps {}–{} are outside the valid range or reversed (circuit length {num_steps}).",
                self.start, self.end
            ));
        }
        Ok(())
    }

    fn check_disjoint(&self, other: &Self) -> Result<(), String> {
        if self.start <= other.end && other.start <= self.end {
            return Err(format!(
                "Section steps {}–{} overlap {}–{} ({}).",
                self.start, self.end, other.start, other.end, other.label
            ));
        }
        Ok(())
    }
}

pub(super) fn validate_sorted_sections<'a>(
    sections: impl Iterator<Item = &'a CircuitSection>,
    num_steps: usize,
) -> Result<(), String> {
    let mut previous = None;
    for section in sections {
        section.validate(num_steps)?;
        if let Some(previous) = previous {
            section.check_disjoint(previous)?;
        }
        previous = Some(section);
    }
    Ok(())
}

impl CircuitData {
    /// Validates annotated ranges in either sorted or unsorted input.
    pub fn validate_sections(&self) -> Result<(), String> {
        let mut ordered: Vec<_> = self.sections.iter().collect();
        ordered.sort_unstable_by_key(|section| section.start);
        validate_sorted_sections(ordered.into_iter(), self.steps.len())
    }
}

/// Group by the operation visible to the student. Mixed parallel columns
/// describe their gate arity without guessing the purpose of the circuit.
#[derive(PartialEq)]
enum ColumnKind<'a> {
    Named(&'a str),
    Gate(&'a super::Gate),
    Matrix,
    SingleWire,
    MultiWire,
    Mixed,
}

impl<'a> ColumnKind<'a> {
    fn of(ops: &'a [super::Operation]) -> Option<Self> {
        let first = ops.first()?;
        let kind = |op: &'a super::Operation| {
            if let Some(name) = op.name.as_deref().filter(|name| !name.trim().is_empty()) {
                Self::Named(name)
            } else if op.matrix.is_some() {
                Self::Matrix
            } else {
                Self::Gate(&op.id)
            }
        };
        let first_kind = kind(first);
        Some(if ops.iter().skip(1).all(|op| kind(op) == first_kind) {
            first_kind
        } else if ops.iter().all(|op| op.qubits.len() == 1) {
            Self::SingleWire
        } else if ops.iter().all(|op| op.qubits.len() > 1) {
            Self::MultiWire
        } else {
            Self::Mixed
        })
    }

    fn annotation(&self, circuit: &Circuit) -> (String, String) {
        let label = match self {
            Self::Named(name) => name,
            Self::Matrix => "Custom matrix",
            Self::SingleWire => "Single-wire gates",
            Self::MultiWire => "Multi-wire gates",
            Self::Mixed => "Mixed gates",
            Self::Gate(gate) => {
                return circuit.registry.get_meta(gate).map_or_else(
                    || (gate.to_string(), String::new()),
                    |meta| (meta.label.clone(), meta.description.clone()),
                )
            }
        };
        (label.to_string(), String::new())
    }
}

impl Circuit {
    /// Insert one authored section after the given number of columns (zero prepends).
    /// Split existing annotations around it and retime the layout's check regions.
    pub fn insert_annotated_steps(
        &mut self,
        after_step: usize,
        steps: Vec<Vec<Operation>>,
        label: String,
        description: String,
    ) -> Result<usize, String> {
        if after_step > self.steps.len() {
            return Err(format!(
                "Choose a step from 0 through {}.",
                self.steps.len()
            ));
        }
        let depth = steps.len();
        if depth == 0 || label.trim().is_empty() {
            return Err("A section needs a label and at least one column.".into());
        }
        if steps
            .iter()
            .flatten()
            .flat_map(|op| &op.qubits)
            .any(|&q| q as usize >= self.num_qubits)
        {
            return Err(format!(
                "The selected gates must fit within the circuit's {} wires.",
                self.num_qubits
            ));
        }
        let mut annotations = self.sections.clone();
        annotations.sort_unstable_by_key(|section| section.start);
        validate_sorted_sections(annotations.iter(), self.steps.len())?;

        self.steps
            .try_reserve(depth)
            .map_err(|e| format!("Cannot insert {depth} columns: {e}"))?;
        let mut insert_at = annotations.partition_point(|section| section.end <= after_step);
        if let Some(section) = annotations
            .get_mut(insert_at)
            .filter(|s| s.start <= after_step)
        {
            let mut tail = section.clone();
            tail.start = after_step + 1;
            section.end = after_step;
            insert_at += 1;
            annotations.insert(insert_at, tail);
        }
        for section in &mut annotations[insert_at..] {
            section.start += depth;
            section.end += depth;
        }
        annotations.insert(
            insert_at,
            CircuitSection {
                automatic: false,
                start: after_step + 1,
                end: after_step + depth,
                label,
                description,
            },
        );
        self.steps.splice(after_step..after_step, steps);
        if let Some(layout) = &mut self.layout {
            layout.insert_columns(after_step, depth);
        }
        self.sections = annotations;
        Ok(depth)
    }

    /// Refreshes only inferred annotations. Authored sections take precedence,
    /// including across empty columns. All ranges use inclusive one-based steps.
    pub fn refresh_automatic_sections(&mut self) {
        let mut authored = std::mem::take(&mut self.sections);
        authored.retain(|section| !section.automatic);
        authored.sort_unstable_by_key(|section| section.start);
        let mut sections = Vec::with_capacity(authored.len());
        let mut step = 1;
        for section in authored {
            self.annotate_gap(step, section.start - 1, &mut sections);
            step = section.end + 1;
            sections.push(section);
        }
        self.annotate_gap(step, self.steps.len(), &mut sections);
        self.sections = sections;
    }

    fn annotate_gap(&self, start: usize, end: usize, sections: &mut Vec<CircuitSection>) {
        let mut previous = None;
        for step in start..=end {
            let current = ColumnKind::of(&self.steps[step - 1]);
            if let Some(kind) = &current {
                if previous.as_ref() == Some(kind) {
                    sections.last_mut().unwrap().end = step;
                } else {
                    let (label, description) = kind.annotation(self);
                    sections.push(CircuitSection {
                        automatic: true,
                        start: step,
                        end: step,
                        label,
                        description,
                    });
                }
            }
            previous = current;
        }
    }

    /// Adds a section, or replaces the section identified by its original first step.
    pub fn set_section(
        &mut self,
        original_start: Option<usize>,
        section: CircuitSection,
    ) -> Result<(), String> {
        section.validate(self.steps.len())?;
        let mut replacing = None;
        let mut overlaps_automatic = false;
        for (index, other) in self.sections.iter().enumerate() {
            if Some(other.start) == original_start {
                replacing = Some(index);
            } else if !section.automatic && other.automatic {
                overlaps_automatic |= section.start <= other.end && other.start <= section.end;
            } else {
                section.check_disjoint(other)?;
            }
        }
        if let Some(index) = replacing {
            self.sections[index] = section;
        } else if original_start.is_none() {
            self.sections.push(section);
        } else {
            return Err("The section being edited no longer exists.".into());
        }
        if overlaps_automatic {
            self.refresh_automatic_sections();
        } else {
            self.sections.sort_unstable_by_key(|section| section.start);
        }
        Ok(())
    }

    pub fn remove_section(&mut self, start: usize) {
        self.sections.retain(|section| section.start != start);
    }

    pub fn section_at(&self, step: usize) -> Option<&CircuitSection> {
        self.sections
            .iter()
            .find(|section| (section.start..=section.end).contains(&step))
    }

    /// Keeps only surviving gate columns after a circuit is shortened.
    pub fn trim_sections(&mut self) {
        let last = self.steps.len();
        self.sections.retain_mut(|section| {
            section.end = section.end.min(last);
            section.start <= section.end
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn section(start: usize, end: usize, label: &str) -> CircuitSection {
        CircuitSection {
            automatic: false,
            start,
            end,
            label: label.into(),
            description: String::new(),
        }
    }

    #[test]
    fn sections_import_in_any_order_and_round_trip() {
        let mut circuit = Circuit::new(1);
        let json = json!({
            "num_qubits": 2,
            "steps": [[], [], [], [], []],
            "sections": [
                {"start": 5, "end": 5, "label": "Readout"},
                {"start": 2, "end": 3, "label": "Couple"}
            ]
        });
        let data: CircuitData = serde_json::from_value(json).unwrap();
        data.validate_sections().unwrap();
        circuit.update_from_data(data).unwrap();
        assert_eq!(
            circuit.sections,
            [section(2, 3, "Couple"), section(5, 5, "Readout")]
        );
        assert_eq!(circuit.section_at(0), None);
        assert_eq!(circuit.section_at(2), circuit.section_at(3));
        assert_eq!(circuit.section_at(3).unwrap().label, "Couple");
        assert_eq!(circuit.section_at(4), None);
        let saved = serde_json::to_value(CircuitData::from(circuit.clone())).unwrap();
        assert_eq!(
            saved["sections"][0],
            json!({"start":2, "end":3, "label":"Couple"})
        );
        let legacy = serde_json::from_value(json!({"num_qubits":1,"steps":[]})).unwrap();
        circuit.update_from_data(legacy).unwrap();
        let saved = serde_json::to_value(CircuitData::from(circuit)).unwrap();
        assert!(saved.get("sections").is_none());
    }

    #[test]
    fn failed_section_import_or_edit_preserves_the_current_circuit() {
        let mut circuit = Circuit::new(1);
        circuit.steps.resize(5, vec![]);
        circuit.set_section(None, section(1, 2, "Encode")).unwrap();
        circuit.set_section(None, section(4, 5, "Read")).unwrap();
        let prior = circuit.sections.clone();
        for invalid in [
            section(0, 2, "First"),
            section(1, 6, "Past end"),
            section(3, 2, "Reversed"),
            section(1, 2, "  "),
            section(2, 4, "Overlap"),
        ] {
            assert!(circuit.set_section(Some(1), invalid.clone()).is_err());
            let mut data = CircuitData::from(circuit.clone());
            data.num_qubits = 4;
            data.sections[0] = invalid;
            assert!(data.validate_sections().is_err());
            assert!(circuit.update_from_data(data).is_err());
            assert_eq!(circuit.num_qubits, 1);
            assert_eq!(circuit.sections, prior);
        }
        assert!(circuit
            .set_section(Some(3), section(3, 3, "Missing"))
            .is_err());
        assert_eq!(circuit.sections, prior);
    }

    #[test]
    fn moving_and_trimming_sections_keeps_surviving_columns() {
        let mut circuit = Circuit::new(2);
        circuit.steps.resize(7, vec![]);
        circuit.set_section(None, section(4, 4, "Read")).unwrap();
        circuit.set_section(None, section(1, 2, "Encode")).unwrap();
        circuit
            .set_section(Some(1), section(5, 7, "Decode"))
            .unwrap();
        circuit.steps.truncate(6);
        circuit.trim_sections();
        assert_eq!(
            circuit.sections,
            [section(4, 4, "Read"), section(5, 6, "Decode")]
        );
        circuit.remove_section(4);
        assert_eq!(circuit.section_at(4), None);
        circuit.steps.truncate(3);
        circuit.trim_sections();
        assert!(circuit.sections.is_empty());
    }
}
