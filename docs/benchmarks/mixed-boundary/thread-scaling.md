# Native thread scaling for batched amplitude lookups

The static selector estimates blocks versus dense using single-worker costs. Here we force each route and vary worker count on the same 256 addresses, gate order and seed. The dense route expands the Clifford+T preparation once into complex f32 amplitudes and runs the suffix with native Rayon kernels. The complex f64 block prototype builds one plan. We tested two levels of parallelism separately: allowing Apple Accelerate to use more threads inside contractions, and evaluating contiguous address chunks on Python threads with private caches and the inner cap set to one. The address-thread variant uses the same single-threaded block run as its one-worker baseline.

| Qubits | Rounds | Seed | Method | 1 worker ms | 2 ms | 4 ms | 8 ms | Speedup at 8 | Peak MiB at 1 / 8 |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 20 | 5 | 311 | Affine → dense | 319.1 | 169.5 | 101.6 | 75.4 | 4.23× | 23.1 / 23.6 |
| 20 | 5 | 311 | Blocks, BLAS cap | 456.4 | 449.3 | 450.0 | 433.7 | 1.05× | 67.1 / 66.9 |
| 22 | 1 | 53 | Affine → dense | 304.2 | 164.7 | 97.0 | 65.6 | 4.64× | 82.9 / 83.5 |
| 22 | 1 | 53 | Blocks, BLAS cap | 11.7 | 11.4 | 11.7 | 11.6 | 1.01× | 30.0 / 30.2 |
| 22 | 1 | 53 | Blocks, address threads | 11.7 | 15.1 | 20.0 | 31.7 | 0.37× | 30.0 / 31.3 |
| 22 | 5 | 53 | Affine → dense | 1,432.1 | 741.7 | 460.4 | 245.0 | 5.85× | 83.1 / 83.6 |
| 22 | 5 | 53 | Blocks, BLAS cap | 1,110.6 | 897.8 | 898.2 | 908.7 | 1.22× | 77.3 / 78.5 |
| 22 | 5 | 53 | Blocks, address threads | 1,110.6 | 595.3 | 575.6 | 663.4 | 1.67× | 77.3 / 278.4 |
| 22 | 5 | 197 | Affine → dense | 1,412.4 | 723.7 | 389.8 | 240.4 | 5.88× | 83.1 / 83.6 |
| 22 | 5 | 197 | Blocks, BLAS cap | 992.9 | 890.8 | 995.2 | 918.3 | 1.08× | 68.8 / 69.0 |
| 100 | 5 | 53 | Blocks, BLAS cap | 53.1 | 53.7 | 54.7 | 54.4 | 0.98× | 30.7 / 30.9 |
| 100 | 5 | 53 | Blocks, address threads | 53.1 | 67.7 | 95.2 | 140.2 | 0.38× | 30.7 / 34.1 |

The 100-qubit row is a separate structured control: a five-round eight-qubit core controls a rotated 92-wire tail. The independent reference sums the two coherent branches using Qulacs amplitudes of the core. A full state vector is infeasible here. [Connected circuit and reference](block_connected.py)

## Measurement

Three fresh processes per configuration on an Apple M1 Max (8 performance and 2 efficiency cores, 32 GB RAM). Within each repetition the order is shuffled. Elapsed time includes planning or affine preparation and expansion, evolution or contraction, and all 256 lookups. Process launch, gate-file parsing, imports and writing the output file are excluded. RSS is the process high-water mark. CPU time divided by elapsed process lifetime is recorded in the CSV; it is an average utilization, not a thread count. The previous benchmarks explicitly capped Rayon and numerical libraries at one. This runner sets each cap before numerical libraries initialize in each fresh worker. NumPy 2.4.6 links to Accelerate here. The BLAS columns are requested caps; the library chooses how much parallel work to use. Address threading and inner BLAS threading were tested separately. [Raw mixed trials](thread-scaling.csv) · [Raw wide trials](thread-scaling-wide.csv)

At 22 qubits and five rounds, both measured seeds favor blocks at one worker and the dense route at two when only the existing implementations are compared. The experimental address threads give blocks an additional option on seed 53: two address workers outperform two dense workers, while four dense workers outperform four address workers. Splitting the work into eight address chunks increased contractions from 1,696 to 4,110 on that circuit, and peak RSS from 77 to 278 MiB. Each worker can reuse tensors within its chunk and may recompute a tensor already cached in another chunk. The shallow case and the 100-wire control have smaller contractions and gained no end-to-end speed from the address threads.

Across the 135 timed processes, all requested amplitudes matched their own route's one-worker output bits. Independent Qulacs checks on the mixed fixtures had maximum complex absolute errors below 6.73e-18 for blocks and 1.73e-9 for dense. The wide control uses a relative-error check because its reference amplitudes are small. Measurements cover native indexed-amplitude batches. Dispatch, sampling and the browser path were unchanged.

Replay with the NumPy/Qulacs environment.

```sh
python docs/benchmarks/mixed-boundary/thread_scaling.py
python docs/benchmarks/mixed-boundary/thread_scaling.py --wide
python docs/benchmarks/mixed-boundary/thread_batch.py
```
