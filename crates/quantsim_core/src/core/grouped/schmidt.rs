//! The Schmidt weights of a tensor product are products of the local weights.
//! Entropies add, but thresholding a numerical rank must happen after multiplication.
use super::GroupedState;
use crate::core::schmidt::{
    cut_weights, CutSpectrumSummary, SchmidtReadout, MAX_SCHMIDT_QUBITS, RANK_WEIGHT_THRESHOLD,
};
use crate::mps_ladder::CutOrder;
use std::collections::BTreeMap;

const MAX_DIM: usize = 1 << (MAX_SCHMIDT_QUBITS / 2);
const LOCAL_WORK: usize = 2 * MAX_DIM * MAX_DIM * MAX_DIM;
const MAX_DISTINCT: usize = 1 << 16;
const PRODUCT_WORK: usize = 1 << 20;

impl GroupedState {
    /// Read the cut using only dense factors spanning it, in their actual
    /// local bit order after gates and swaps. An entirely local factor,
    /// including a symbolic phase factor, has zero bipartite entropy.
    pub fn cut_readout(
        &self,
        order: CutOrder,
        left_sites: usize,
    ) -> Result<CutSpectrumSummary, String> {
        let sites = order.site_count(self.num_qubits)?;
        if !(1..sites).contains(&left_sites) {
            return Err("The cut must have at least one site on each side.".into());
        }
        if self
            .phase
            .as_ref()
            .is_some_and(|p| order.crosses(&p.wires, self.num_qubits, left_sites))
        {
            return Err("This cut crosses a symbolic phase factor.".into());
        }
        let mut work = LOCAL_WORK;
        let mut entropy_bits = 0.;
        let mut certified_rank = Some(crate::BasisIndex::from(1u8));
        let mut count = ProductCount::new();
        for factor in &self.factors {
            if !order.crosses(&factor.wires, self.num_qubits, left_sites) {
                continue;
            }
            let mask = factor
                .wires
                .iter()
                .enumerate()
                .fold(0usize, |mask, (bit, &q)| {
                    mask | (usize::from((q as usize) % sites < left_sites) << bit)
                });
            let left = mask.count_ones() as usize;
            let dim = 1usize << left.min(factor.wires.len() - left);
            let amplitudes = factor.amplitudes();
            let cost = amplitudes
                .len()
                .saturating_mul(dim)
                .saturating_add(dim.saturating_pow(3));
            if amplitudes.len() > work {
                return Err("The crossing factors exceed the grouped cut readout limit.".into());
            }
            let allow_gram = dim <= MAX_DIM && cost <= work;
            let spectrum = cut_weights(amplitudes.len(), mask, allow_gram, |i| amplitudes[i])?;
            work -= if spectrum.certified_rank.is_some() {
                amplitudes.len()
            } else {
                cost
            };
            certified_rank = certified_rank
                .zip(spectrum.certified_rank)
                .map(|(total, local)| total * local);
            let mut weights = spectrum.weights;
            entropy_bits +=
                SchmidtReadout::from_weights(weights.as_slice(), spectrum.trace).entropy_bits;
            weights.apply(|w| *w = (*w / spectrum.trace).clamp(0., 1.));
            count.include(weights.as_mut_slice());
        }
        Ok(CutSpectrumSummary {
            rank: count.rank(),
            certified_rank,
            entropy_bits,
        })
    }
}

struct ProductCount {
    // Positive f64 bit patterns sort in numerical order. Equal products carry
    // a multiplicity, e.g. every Schmidt weight of 39 Bell pairs fits one key.
    products: Option<BTreeMap<u64, u64>>,
    largest: f64,
    remaining: usize,
}
impl ProductCount {
    fn new() -> Self {
        Self {
            products: Some(BTreeMap::from([(1f64.to_bits(), 1)])),
            largest: 1.,
            remaining: PRODUCT_WORK,
        }
    }
    fn include(&mut self, weights: &mut [f64]) {
        weights.sort_unstable_by(|a, b| b.total_cmp(a));
        self.largest *= weights[0];
        if self.largest <= RANK_WEIGHT_THRESHOLD {
            self.products = None;
            return;
        }
        let Some(previous) = self.products.take() else {
            return;
        };
        let mut next = BTreeMap::new();
        for group in weights.chunk_by(|a, b| a == b) {
            if group[0] <= RANK_WEIGHT_THRESHOLD {
                break;
            }
            for (&bits, &multiplicity) in previous.iter().rev() {
                if self.remaining == 0 {
                    return;
                }
                self.remaining -= 1;
                let p = f64::from_bits(bits) * group[0];
                if p <= RANK_WEIGHT_THRESHOLD {
                    break;
                }
                // Every counted mode carries more than 1e-12 probability.
                *next.entry(p.to_bits()).or_insert(0) += multiplicity * group.len() as u64;
                if next.len() > MAX_DISTINCT {
                    return;
                }
            }
        }
        self.products = Some(next);
    }
    fn rank(&self) -> Option<u64> {
        if self.largest <= RANK_WEIGHT_THRESHOLD {
            Some(0)
        } else {
            self.products.as_ref().map(|p| p.values().sum())
        }
    }
}
