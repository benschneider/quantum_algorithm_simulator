# Full-depth comparison on 2,097,152 published amplitudes

All three bond-32 MPS routing methods produced conditional linear XEB within 0.00082 of zero on the same 53-qubit, 20-cycle seed-0 circuit. The reference distribution scored 0.99865 against itself on this slice. In particular, reducing the routing SWAP count from 2,660 to 1,861 gave no improvement on this check. [Measured results](published_slice.json)

| Routing | Routing SWAPs | Probability mass of slice | Conditional expected linear XEB | Conditional probability Pearson r | Squared conditional state overlap |
|---|---:|---:|---:|---:|---:|
| Published reference | — | 2.32615 × 10⁻¹⁰ | 0.9986503 | 1 | 1 |
| Restore | 2,660 | 2.00908 × 10⁻¹⁰ | +0.0008197 | +0.0004694 | 1.404 × 10⁻⁷ |
| Retain | 3,915 | 1.82441 × 10⁻¹⁰ | −0.0003259 | −0.0001434 | 1.730 × 10⁻⁷ |
| Planned | 1,861 | 5.21009 × 10⁻¹⁰ | −0.0006981 | −0.0002596 | 8.687 × 10⁻⁸ |

Pan and Zhang published complex amplitudes for the slice obtained by fixing 32 output wires to zero and ranging over every configuration of the other 21. The table above weights all 2²¹ configurations by their conditional probabilities. If $P_S$ and $Q_S$ are the reference and MPS masses of the slice, its expected linear XEB is $2^{21}\sum_{x\in S}(p_x/P_S)(q_x/Q_S)-1$. A uniform conditional distribution scores zero. The squared overlap uses complex amplitudes with each projected state normalized by the square root of its slice mass. A score for the unrestricted million-shot batch would also require reference probabilities outside this slice. [Reference and wire list](https://github.com/Fanerst/simulate_sycamore/tree/0fa882fcece3b0569753df1304594972c4b3ae4a#explanation-of-data) · [Paper](https://arxiv.org/abs/2103.03074)

## Verification and reproduction

The authors assign each wire its zero-based position in `QUBIT_ORDER` and read the corresponding character of the output bitstring. Their circuit blob matches the local source byte for byte. The archive contains a two-column `probs.txt` with one explicit 53-bit label and one complex amplitude per row. The scorer checks the archive digest and every label against the specified fixed zeros and open-wire count order. It reads the data directly from the compressed archive. [Authors’ wire assignment](https://github.com/Fanerst/simulate_sycamore/blob/0fa882fcece3b0569753df1304594972c4b3ae4a/bighead/loadtensor/tensors.py#L14-L42) · [Authors’ bitstring convention](https://github.com/Fanerst/simulate_sycamore/blob/0fa882fcece3b0569753df1304594972c4b3ae4a/bighead/sycamore.py#L417-L431)

The scorer evolves each MPS over all 81 moments, fixes the 32 output indices, and contracts from both ends before joining the open halves. It restores logical bit order, checks 25 complex amplitudes per route with individual full-string contractions, and verifies the total probability mass independently by contracting the projected MPS with its conjugate. Peak process RSS for checking all three routes was 403 MiB. [Scorer](published_slice.py)

Run from this directory using Python 3.13.2, Cirq Core 1.7.0, and NumPy 2.5.5, with the matching public source and archive. Input digests and complex overlaps are in the result file. [Pinned circuit](https://github.com/Fanerst/simulate_sycamore/blob/0fa882fcece3b0569753df1304594972c4b3ae4a/data/circuit_n53_m20_s0_e0_pABCDCDAB.py) · [Pinned amplitude archive](https://raw.githubusercontent.com/Fanerst/simulate_sycamore/0fa882fcece3b0569753df1304594972c4b3ae4a/data/probs.tar.bz2)

```sh
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python published_slice.py SOURCE.py probs.tar.bz2
```
