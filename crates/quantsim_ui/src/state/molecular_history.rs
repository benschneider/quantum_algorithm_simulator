//! Native, session-local recording. A page starts with the preceding marginal
//! vector, then stores authored operations and only changed probability bits.
//! The page directory is also on disk, so random access has constant RAM cost.
use super::CircuitState;
use quantsim_core::{circuit::Circuit, types::Operation};
use std::io::{self, Cursor, Read, Seek, SeekFrom, Write};
use tempfile::NamedTempFile;

pub(crate) const PAGE: usize = 128;
type Column = (Vec<Operation>, Vec<Option<f64>>);

#[derive(Debug, Default)]
pub(crate) struct MolecularHistory {
    files: Option<(NamedTempFile, NamedTempFile)>,
    pub(crate) original: Option<Circuit>,
    pub(crate) evicted: usize,
    count: usize,
    gates: usize,
    committed_bytes: u64,
    pending: Vec<u8>,
    previous: Vec<Option<f64>>,
    encoded: Vec<u8>,
    pub(crate) view: Option<Page>,
    pub(crate) scroll_to_selection: bool,
    pub(crate) live_readout: Option<super::SimulationState>,
}

#[derive(Debug)]
pub(crate) struct Page {
    pub first: usize,
    pub selected: usize,
    pub circuit: Circuit,
}

impl MolecularHistory {
    pub(crate) fn len(&self) -> usize {
        self.count
    }

    pub(crate) fn begin(&mut self, circuit: &Circuit) -> Result<(), String> {
        if self.files.is_none() {
            let create =
                || NamedTempFile::new().map_err(|e| format!("Could not create gate history: {e}"));
            self.files = Some((create()?, create()?));
            self.original = Some(circuit.clone());
            self.previous.resize(circuit.num_qubits, None);
        }
        Ok(())
    }

    pub(crate) fn clear(&mut self) {
        *self = Self::default();
    }

    pub(crate) fn record(
        &mut self,
        ops: &[Operation],
        probabilities: &[Option<f64>],
    ) -> Result<(), String> {
        let (data, index) = self
            .files
            .as_mut()
            .ok_or("Gate history is not initialized.")?;
        if probabilities.len() != self.previous.len() {
            return Err("Gate-history wire count changed.".into());
        }
        // Complete any fallible encoding before modifying the pending page.
        self.encoded.clear();
        serde_json::to_writer(&mut self.encoded, ops).map_err(|e| e.to_string())?;
        let size = u32::try_from(self.encoded.len()).map_err(|_| "Gate column exceeds 4 GiB")?;
        let start = self.pending.len();
        if self.count.is_multiple_of(PAGE) {
            for p in &self.previous {
                self.pending.extend(bits(*p).to_le_bytes());
            }
        }
        self.pending.extend(size.to_le_bytes());
        self.pending.extend(&self.encoded);
        let at = self.pending.len();
        self.pending.extend(0u32.to_le_bytes());
        let mut changes = 0u32;
        for (q, (old, new)) in self.previous.iter().zip(probabilities).enumerate() {
            if old != new {
                changes += 1;
                self.pending.extend((q as u32).to_le_bytes());
                self.pending.extend(bits(*new).to_le_bytes());
            }
        }
        self.pending[at..at + 4].copy_from_slice(&changes.to_le_bytes());
        if (self.count + 1).is_multiple_of(PAGE) {
            let len = self.pending.len() as u64;
            let result: io::Result<()> = (|| {
                data.seek(SeekFrom::Start(self.committed_bytes))?;
                data.write_all(&self.pending)?;
                index.seek(SeekFrom::Start((self.count / PAGE) as u64 * 16))?;
                index.write_all(&self.committed_bytes.to_le_bytes())?;
                index.write_all(&len.to_le_bytes())
            })();
            if let Err(e) = result {
                self.pending.truncate(start);
                return Err(format!("Could not archive catalyst gates: {e}"));
            }
            self.committed_bytes += len;
            self.pending.clear();
        }
        self.count += 1;
        self.gates += ops.len();
        self.previous.copy_from_slice(probabilities);
        Ok(())
    }

    fn page(&self, number: usize) -> io::Result<std::borrow::Cow<'_, [u8]>> {
        if number == self.count / PAGE {
            return Ok((&self.pending[..]).into());
        }
        let (data, index) = self
            .files
            .as_ref()
            .ok_or_else(|| io::Error::other("No gate history"))?;
        let mut index = index.reopen()?;
        index.seek(SeekFrom::Start(number as u64 * 16))?;
        let offset = u64::from_le_bytes(bytes(&mut index)?);
        let len = u64::from_le_bytes(bytes(&mut index)?);
        let mut data = data.reopen()?;
        data.seek(SeekFrom::Start(offset))?;
        let mut contents = vec![0; usize::try_from(len).map_err(io::Error::other)?];
        data.read_exact(&mut contents)?;
        Ok(contents.into())
    }

    fn scan(
        &self,
        start: usize,
        end: usize,
        with_values: bool,
        mut emit: impl FnMut(usize, Vec<Operation>, &[Option<f64>]) -> Result<(), String>,
    ) -> Result<(), String> {
        if start == 0 || end < start || end > self.count {
            return Err("Column is outside the recorded history.".into());
        }
        let mut values = Vec::new();
        for page in (start - 1) / PAGE..=(end - 1) / PAGE {
            let data = self.page(page).map_err(|e| e.to_string())?;
            let mut reader = Cursor::new(&data[..]);
            values.clear();
            if with_values {
                for _ in &self.previous {
                    values.push(prob(&mut reader)?);
                }
            } else {
                reader.set_position((self.previous.len() * 8) as u64);
            }
            for step in page * PAGE + 1..=end.min((page + 1) * PAGE) {
                let len = u32val(&mut reader)? as usize;
                let from = reader.position() as usize;
                let row = data
                    .get(from..from + len)
                    .ok_or("Truncated gate history.")?;
                reader.set_position((from + len) as u64);
                let changed = u32val(&mut reader)?;
                if with_values {
                    for _ in 0..changed {
                        let q = u32val(&mut reader)? as usize;
                        *values.get_mut(q).ok_or("Invalid recorded wire.")? = prob(&mut reader)?;
                    }
                } else {
                    reader.set_position(reader.position() + u64::from(changed) * 12);
                }
                if step >= start {
                    emit(
                        step,
                        serde_json::from_slice(row).map_err(|e| e.to_string())?,
                        &values,
                    )?;
                }
            }
        }
        Ok(())
    }

    pub(crate) fn read(&self, step: usize) -> Result<Column, String> {
        let mut out = None;
        self.scan(step, step, true, |_, ops, p| {
            out = Some((ops, p.to_vec()));
            Ok(())
        })?;
        out.ok_or_else(|| "Missing recorded column.".into())
    }

    pub(crate) fn show(&mut self, step: usize) -> Result<Vec<Option<f64>>, String> {
        let first = (step.checked_sub(1).ok_or("Select a recorded column.")? / PAGE) * PAGE + 1;
        let (_, values) = self.read(step)?;
        if !self
            .view
            .as_ref()
            .is_some_and(|p| p.first == first && step < first + p.circuit.steps.len())
        {
            let mut circuit = Circuit::new(self.previous.len());
            circuit
                .qubit_roles
                .clone_from(&self.original.as_ref().unwrap().qubit_roles);
            self.scan(
                first,
                (first + PAGE - 1).min(self.count),
                false,
                |_, ops, _| {
                    circuit.steps.push(ops);
                    Ok(())
                },
            )?;
            // Authored sections before the first deferred column keep their
            // original coordinates in the stream; later sections can shift.
            let original = self.original.as_ref().unwrap();
            let explicit_prefix = original.steps.iter().position(|ops|
                ops.iter().any(|op| op.evolution.is_some())).unwrap_or(original.steps.len());
            let last = first + circuit.steps.len() - 1;
            for section in &original.sections {
                if section.end <= explicit_prefix && section.start <= last && first <= section.end {
                    let mut section = section.clone();
                    section.start = section.start.max(first) - first + 1;
                    section.end = section.end.min(last) - first + 1;
                    circuit.sections.push(section);
                }
            }
            self.view = Some(Page {
                first,
                selected: step,
                circuit,
            });
        }
        self.view.as_mut().unwrap().selected = step;
        Ok(values)
    }
}

fn bytes<const N: usize>(reader: &mut impl Read) -> io::Result<[u8; N]> {
    let mut value = [0u8; N];
    reader.read_exact(&mut value)?;
    Ok(value)
}
fn u32val(reader: &mut impl Read) -> Result<u32, String> {
    bytes(reader)
        .map(u32::from_le_bytes)
        .map_err(|e| e.to_string())
}
fn bits(value: Option<f64>) -> u64 {
    value.unwrap_or(f64::NAN).to_bits()
}
fn prob(reader: &mut impl Read) -> Result<Option<f64>, String> {
    let p = f64::from_le_bytes(bytes(reader).map_err(|e| e.to_string())?);
    Ok((!p.is_nan()).then_some(p))
}

impl CircuitState {
    pub fn recorded_molecular_steps(&self) -> usize {
        self.molecular_history.len()
    }
    pub fn recorded_molecular_gates(&self) -> usize {
        self.molecular_history.gates
    }
    /// Space occupied by the data and page-directory files; latest page is still buffered.
    pub fn molecular_archive_bytes(&self) -> u64 {
        self.molecular_history.committed_bytes
            + (self.recorded_molecular_steps() / PAGE) as u64 * 16
    }
    pub fn molecular_history_page_start(&self) -> usize {
        self.molecular_history
            .view
            .as_ref()
            .map_or(self.molecular_history.evicted + 1, |p| p.first)
    }
    pub fn read_molecular_step(
        &self,
        step: usize,
    ) -> Result<(Vec<Operation>, Vec<Option<f64>>), String> {
        self.molecular_history.read(step)
    }
}

impl CircuitState {
    pub fn inspected_molecular_step(&self) -> Option<usize> {
        self.molecular_history
            .view
            .as_ref()
            .map(|page| page.selected)
    }
}

pub(crate) fn with_display_page<T>(
    state: &mut super::AppState,
    draw: impl FnOnce(&mut super::AppState) -> T,
) -> T {
    let Some(page) = state.circuit_state.molecular_history.view.as_mut() else {
        return draw(state);
    };
    std::mem::swap(&mut state.circuit_state.circuit, &mut page.circuit);
    let steps = std::mem::replace(
        &mut state.circuit_state.num_timesteps,
        state.circuit_state.circuit.steps.len(),
    );
    let selected = std::mem::replace(
        &mut state.ui_state.current_timestep,
        page.selected - page.first + 1,
    );
    let result = draw(state);
    let page = state
        .circuit_state
        .molecular_history
        .view
        .as_mut()
        .expect("UI changes are queued");
    std::mem::swap(&mut state.circuit_state.circuit, &mut page.circuit);
    state.ui_state.current_timestep = selected;
    state.circuit_state.num_timesteps = steps;
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use quantsim_core::types::Gate;
    #[test]
    fn seeks_across_committed_pages_and_partial_tail_preserving_edits_and_missing_readouts() {
        let mut h = MolecularHistory::default();
        h.begin(&Circuit::new(3)).unwrap();
        let gate = |s: usize| {
            let mut op = Operation::new(Gate::CZPow, vec![2, 0], vec![-(s as f32) * 1.0e-15]);
            op.name = Some(format!("source gate {s}"));
            op
        };
        let values = |s: usize| {
            [
                Some(0.0),
                Some(s as f64 / 1024.),
                (s % 3 != 0).then_some(0.5),
            ]
        };
        for s in 1..=PAGE * 2 + 1 {
            h.record(&[gate(s)], &values(s)).unwrap();
        }
        for s in [1, PAGE, PAGE + 1, PAGE * 2, PAGE * 2 + 1, 3] {
            let (g, p) = h.read(s).unwrap();
            assert_eq!(g, [gate(s)]);
            assert_eq!(p, values(s));
        }
        assert!(h.read(0).is_err());
        assert!(h.read(PAGE * 2 + 2).is_err());
        assert_eq!(h.show(PAGE + 1).unwrap(), values(PAGE + 1));
        assert_eq!(h.view.as_ref().unwrap().circuit.steps[0], [gate(PAGE + 1)]);
        assert_eq!(h.pending.len() < h.committed_bytes as usize, true);
    }
}
