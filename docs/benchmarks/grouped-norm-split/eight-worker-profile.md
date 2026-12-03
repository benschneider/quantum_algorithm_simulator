# Eight-worker evolution profile on long-range rotations and CX

December 3, 2026, Apple M1 Max. Five fresh processes per build and circuit applied eight rounds to 22 qubits, then read 256 complex amplitudes and three wire probabilities. Each run used eight Rayon workers. Instrumented and ordinary release builds alternated. For each seed, all 515 printed readout components matched across builds and runs. Each process measured elapsed wall time. [Raw measurements and readout hashes](eight-worker-profile.csv)

| Base seed | Ordinary evolution | Profiled evolution | Large-factor gates | Ordered norm | Division including pivot | Other evolution¹ | Ordinary readout |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 459.0 ms | 465.5 ms | 101.9 ms | 235.6 ms | 103.8 ms | 24.2 ms | 19.7 ms |
| 103 | 459.0 ms | 464.6 ms | 99.2 ms | 233.2 ms | 99.3 ms | 32.7 ms | 19.7 ms |
| 197 | 541.4 ms | 547.5 ms | 119.3 ms | 275.1 ms | 124.6 ms | 28.3 ms | 19.7 ms |

¹ Other evolution includes joins, split checks, smaller factors and timing overhead. Cells are medians calculated per column. The stage timers cover factors with at least 65,536 entries. The norm timers below cover its parallel path, which starts at 262,144 entries.

| Base seed | Estimate tile sums and prefixes | Compute rounding transfers | Apply transfers and replay rejected tiles | Replayed / total tiles |
|---:|---:|---:|---:|---:|
| 53 | 111.4 ms | 109.4 ms | 15.2 ms | 1,597 / 88,704 |
| 103 | 109.0 ms | 108.0 ms | 16.0 ms | 1,656 / 87,520 |
| 197 | 128.1 ms | 127.9 ms | 18.2 ms | 1,939 / 102,528 |

The ordered norm took about half of evolution time on every seed. The first two norm passes each read the full factor, together accounting for about 93% of norm time. The serial stage replayed 1.8–1.9% of tiles. On seed 53, eliminating serial application and replay entirely would recover at most the measured 15.2 ms. The more substantial target is the 111.4 ms estimate pass, provided a cheaper estimate preserves the exact replay fallback. Any such experiment should include sparse and late-support factors as well as the dense long-range circuits.

The control was the same release worker as the preceding grouped comparison. The measured binary SHA-256 was `8fe4afa5e3fd01a5ad4907b7cdecc57365bb660cbb61a9f712dea0705134076c`. The instrumented binary SHA-256 was `3f35b2f16d511479afb22c28f2c267aa2d30492bc7568e9a456e8dc3e1606be0`. It used the frozen grouped-evolution sources and the same gate list, with counters at the boundaries of the ordered-norm phases. No shot sampler ran inside these measurements. [Worker](../dense-crossover/worker.rs) · [Ordered norm implementation](../../../crates/quantsim_core/src/core/grouped/ordered_norm.rs)

## Independent accumulators for the estimate pass

An isolated build computed each tile's estimated mass in eight independent accumulators, still reading every amplitude. The estimate only selects a binary exponent. The first nonzero tile, including one after a long empty prefix, accumulated in the original order before returning an exact tile sum. Every subsequent transfer retained its parity and boundary checks.

| Base seed | Current evolution | Experimental evolution | Faster pairs out of seven |
|---:|---:|---:|---:|
| 53 | 461.6 ms | 459.0 ms | 4 |
| 103 | 465.6 ms | 456.7 ms | 5 |
| 197 | 534.1 ms | 530.9 ms | 5 |

Fresh processes alternated at eight workers for each circuit. The median evolution time fell by 0.6–1.9%. Each of the three 4,194,304-entry vectors was byte-identical to the optimized control. All 66 wire probabilities and group orders and all 9,216 seeded shots matched. The production norm retains the existing estimate pass. [Circuit trials](eight-worker-profile-estimate-trials.csv) · [Full-state checks](eight-worker-profile-estimate-checks.csv)

On isolated 22-wire factors the ordered norm took 1.347 / 1.320 ms for dense input, 0.712 / 0.694 ms for two separated nonzeros, 0.831 / 0.799 ms for late support and 1.342 / 1.318 ms for a comb with one nonzero every 32 entries (current / experiment). All isolated outputs matched sequential binary64 accumulation bit for bit at widths 18, 20 and 22. The small circuit-level change makes eliminating a full pass a more promising experiment than adjusting the estimate's addition order. [Norm controls](eight-worker-profile-estimate-micro.csv)
