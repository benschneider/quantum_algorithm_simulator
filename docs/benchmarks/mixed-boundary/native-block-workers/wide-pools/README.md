# Does dense overtake blocks with more workers?

The native worker benchmark ran on an M1 Max with eight performance cores and two efficiency cores, ten physical and ten logical cores in total. A pool of 16 or 32 workers therefore measures oversubscription. It cannot establish a crossover on a machine with 16 or 32 physical cores.

Median end-to-end milliseconds per 256-address batch:

| Seed | Method | 1 worker | 4 workers | 8 workers | 10 workers | 16 workers | 32 workers |
|---:|---|---:|---:|---:|---:|---:|---:|
| 53 | Blocks | 45.6 | 40.5 | 43.7 | 45.3 | 48.4 | 61.2 |
| 53 | Dense | 1,417.8 | 387.4 | 239.1 | 229.5 | 233.6 | 280.3 |
| 197 | Blocks | 150.5 | 74.2 | 84.8 | 93.5 | 97.1 | 131.8 |
| 197 | Dense | 1,424.8 | 386.9 | 236.6 | 227.0 | 232.9 | 277.0 |
| 311 | Blocks | 163.2 | 87.7 | 108.1 | 126.6 | 145.8 | 200.9 |
| 311 | Dense | 1,437.1 | 386.9 | 242.2 | 225.9 | 230.0 | 306.7 |

Dense reached its lowest median at ten workers on each circuit. Blocks reached its lowest at four. At their best measured counts, dense took 5.67×, 3.06× and 2.57× the block times. All 144 timed batches matched each route's one-worker amplitudes byte for byte. The 108 ordered shot streams matched their respective one-worker references.

Each circuit has 22 qubits and 324 gates. Each fresh release process answered the same 256 indexed-amplitude queries. We used two shuffled orders of all twelve route and worker-count combinations, each followed by its reverse, giving four timings per cell. The timer includes preparation, planning and all lookups. Process launch, output writing, Qulacs verification and sampling are outside the timer. [Timing and peak RSS by trial](trials.csv) · [Ordered shot checks](shots.csv)

The following command reproduces the wider sweep from the repository root in the benchmark's Qulacs Python environment.

```sh
PYTHONPATH=docs/benchmarks/mixed-boundary python - <<'PY'
import native_block_workers as sweep
sweep.COUNTS = (1, 4, 8, 10, 16, 32)
sweep.run(sweep.HERE / 'native-block-workers' / 'wide-pools', None)
PY
```
