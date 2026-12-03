//! Prepared readout for one immutable, complete sign-phase circuit.
use super::{cdf, clifford, decode, factored, Circuit, Op};
use std::sync::OnceLock;

enum Sampler {
    Weighted(cdf::Plan),
    Affine(clifford::Plan),
}

pub struct Readout {
    index: factored::Index,
    n: usize,
    ops: Vec<Op>,
    clifford: bool,
    sign: f64,
    sampler: OnceLock<Result<Sampler, String>>,
}

impl Readout {
    pub fn new(c: &Circuit) -> Result<Self, String> {
        let ops = decode(c)?;
        let index = factored::compile(c.num_qubits, &ops, 16)?;
        let clifford = !ops.iter().any(|op| matches!(op, Op::Ccz(..)));
        let sign = if clifford { index.public_sign() } else { 1. };
        Ok(Self {
            n: c.num_qubits,
            index,
            ops,
            clifford,
            sign,
            sampler: OnceLock::new(),
        })
    }
    pub fn amplitude(&self, address: u64) -> f64 {
        self.sign * self.index.amplitude(address)
    }
    pub fn entries(&self) -> usize {
        self.index.entries()
    }
    pub fn cdf_entries(&self) -> usize {
        match self.sampler.get() {
            Some(Ok(Sampler::Weighted(p))) => p.entries(),
            _ => 0,
        }
    }
    fn build_sampler(&self) -> Result<Sampler, String> {
        if self.clifford {
            clifford::Plan::build(&self.index).map(Sampler::Affine)
        } else {
            cdf::Plan::build(self.n, &self.ops, &self.index).map(Sampler::Weighted)
        }
    }
    pub fn sample(&self, shots: usize, seed: u64) -> Result<Vec<u64>, String> {
        if shots == 0 {
            return Ok(Vec::new());
        }
        self.sampler
            .get_or_init(|| self.build_sampler())
            .as_ref()
            .map_err(Clone::clone)
            .map(|p| p.sample(shots, seed))
    }
    // Benchmark control: identical index, freshly prepared sampler per call.
    pub fn sample_rebuilt(&self, shots: usize, seed: u64) -> Result<Vec<u64>, String> {
        if shots == 0 {
            return Ok(Vec::new());
        }
        Ok(self.build_sampler()?.sample(shots, seed))
    }
}

impl Sampler {
    fn sample(&self, shots: usize, seed: u64) -> Vec<u64> {
        match self {
            Self::Weighted(plan) => plan.sample(shots, seed),
            Self::Affine(plan) => plan.sample(shots, seed),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::automatic;
    #[test]
    fn cdf_is_lazy_and_each_batch_reseeds() {
        let mut ops: Vec<_> = (0..3).map(Op::H).collect();
        ops.push(Op::Ccz(0, 1, 2));
        ops.extend((0..3).map(Op::H));
        let c = automatic::author(3, &ops);
        let state = Readout::new(&c).unwrap();
        assert_eq!(state.amplitude(0), 0.75);
        assert_eq!(state.sample(0, 7).unwrap(), Vec::<u64>::new());
        assert!(state.sampler.get().is_none());
        for seed in [77, 13, 77] {
            assert_eq!(
                state.sample(64, seed).unwrap(),
                state.sample_rebuilt(64, seed).unwrap()
            );
            assert_eq!(state.cdf_entries(), 8);
        }
    }
}
