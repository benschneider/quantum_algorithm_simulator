//! Consecutive verified compiler pages with bounded read-ahead.
use super::{compiler, drain, Child, Operation};
use std::{
    io::{self, BufRead, BufReader},
    sync::mpsc::{sync_channel, Receiver, TryRecvError},
    thread::{self, JoinHandle},
};

#[derive(Debug)]
pub(crate) struct PowerStream {
    cursor: Operation,
    pages: Receiver<Result<Vec<Operation>, String>>,
    child: Child,
    stderr: Option<JoinHandle<io::Result<String>>>,
}

impl PowerStream {
    pub(crate) fn start(original: &Operation) -> Result<Self, String> {
        let count = original
            .evolution
            .as_ref()
            .and_then(|power| power.primitive_gates())
            .ok_or("Invalid controlled molecular evolution.")?;
        let mut child = compiler(original, "--power-stream", count)?;
        let stdout = child.stdout.take().expect("piped compiler stdout");
        let stderr = Some(drain(child.stderr.take().expect("piped compiler stderr")));
        let (sender, pages) = sync_channel(1);
        thread::spawn(move || {
            for line in BufReader::new(stdout).lines() {
                let page = line
                    .map_err(|e| format!("Reading catalyst compiler stream: {e}"))
                    .and_then(|json| {
                        serde_json::from_str(&json)
                            .map_err(|e| format!("Invalid catalyst compiler page: {e}"))
                    });
                let failed = page.is_err();
                if sender.send(page).is_err() || failed {
                    break;
                }
            }
        });
        Ok(Self {
            cursor: original.clone(),
            pages,
            child,
            stderr,
        })
    }

    pub(crate) fn matches(&self, op: &Operation) -> bool {
        &self.cursor == op
    }

    pub(crate) fn take(&mut self, expected: &Operation) -> Option<Result<Vec<Operation>, String>> {
        if !self.matches(expected) {
            return Some(Err(
                "Molecular power changed while the compiler was streaming.".into(),
            ));
        }
        match self.pages.try_recv() {
            Ok(page) => Some(page.and_then(|mut gates| {
                let power = expected.evolution.as_ref().unwrap();
                let remaining = power.primitive_gates().ok_or("Invalid molecular power.")?;
                if gates.len() as u128 != remaining.min(2048) {
                    return Err("Catalyst compiler returned an incomplete primitive page.".into());
                }
                expected.remap_evolution_primitives(&mut gates)?;
                self.cursor.evolution.as_mut().unwrap().skip_primitives += gates.len() as u128;
                Ok(gates)
            })),
            Err(TryRecvError::Empty) => None,
            Err(TryRecvError::Disconnected) => {
                match self.child.try_wait() {
                    Ok(None) => return None,
                    Err(e) => return Some(Err(format!("Checking catalyst compiler: {e}"))),
                    Ok(Some(_)) => {}
                }
                let error = self
                    .stderr
                    .take()
                    .and_then(|h| h.join().ok())
                    .and_then(Result::ok)
                    .unwrap_or_default();
                Some(Err(format!(
                    "Catalyst stream ended before its declared number of gates. {}",
                    error.trim()
                )))
            }
        }
    }
}

impl Drop for PowerStream {
    fn drop(&mut self) {
        if !matches!(self.child.try_wait(), Ok(Some(_))) {
            let _ = self.child.kill();
            let _ = self.child.wait();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{Duration, Instant};

    #[test]
    #[ignore = "requires the downloaded catalyst FCIDUMPs and python3"]
    fn consecutive_pages_match_existing_compiler_on_edited_wires() {
        let circuit = quantsim_core::circuits::load_template("ruthenium_barrier_full.qpe").unwrap();
        let mut op = circuit.steps[50][1].clone();
        op.qubits.swap(1, 2);
        let mut stream = PowerStream::start(&op).unwrap();
        let deadline = Instant::now() + Duration::from_secs(30);
        for _ in 0..2 {
            let mut reference = super::super::start(0, 0, op.clone(), 2048).unwrap();
            let streamed = loop {
                if let Some(page) = stream.take(&op) {
                    break page.unwrap();
                }
                assert!(Instant::now() < deadline);
                thread::sleep(Duration::from_millis(1));
            };
            let direct = loop {
                if let Some(page) = reference.take_gates() {
                    break page.unwrap();
                }
                assert!(Instant::now() < deadline);
                thread::sleep(Duration::from_millis(1));
            };
            assert_eq!(streamed, direct);
            assert!(!stream.matches(&op));
            op.evolution.as_mut().unwrap().skip_primitives += streamed.len() as u128;
            assert!(stream.matches(&op));
        }
    }
}
