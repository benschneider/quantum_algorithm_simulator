# Does the lookup correction transfer to first and repeated browser calls?

5 December 2026 · Actual Chrome 157.0.8103.79 and Safari 27.2 on one Apple M1 Max. The [Node/WebAssembly checkpoint](WASM.md) is 90c6126. We kept the same [native coefficients](cost_weights.csv) and 1.25× combined setup estimate throughout. Both policies are benchmark-only. The core and editor are unchanged.

## Results near the switch

We tested the 108 cells at 1.1× the original predicted crossover in the [Node matrix](wasm_matrix.csv). This is the slice where the policies differed when a combined table fit. The limits cap retained lookup payload. They exclude layout storage, scratch space and the rest of the Wasm heap. Both policies see the same shots and budget. There are 36 workload/seed/noise combinations at each limit. The number eligible to build a combined table grows with the limit. The other 44 cells across the three budgets are controls with identical selections.

For each cell and phase take the median per-call time for each policy. Typical savings are one minus the geometric mean of adjusted/original ratios, expressed as percentages. Total savings use the sums of cell medians, weighting longer jobs more heavily. Positive values favor the adjusted estimate. The table uses the [balanced foreground subset](browser_clean_summary.csv) of both sessions. Each row includes only eligible workloads.

| Browser | Lookup limit | Eligible | Typical savings, first / repeated | Total savings, first / repeated |
|---|---:|---:|---:|---:|
| Chrome | 16 KiB | 8 | −0.08% / −0.51% | −1.84% / −0.71% |
| Chrome | 128 KiB | 20 | 3.69% / 2.59% | 6.95% / 5.40% |
| Chrome | 1 MiB | 36 | 5.32% / 2.92% | 8.17% / 4.98% |
| Safari | 16 KiB | 8 | 8.44% / 9.94% | 8.36% / 10.92% |
| Safari | 128 KiB | 20 | 5.50% / 6.28% | 3.93% / 2.67% |
| Safari | 1 MiB | 36 | 4.53% / 1.98% | 3.07% / −1.78% |

![Typical and total time saved near the predicted crossover](browser_map.png)

**Chrome.** At the larger two budgets all eight retained blocks favor the adjustment in both phases. At 16 KiB the results are close to a tie, with signs varying between blocks. At 1 MiB, first-call savings by rank are −1.7%, +8.7% and +8.6% for ranks 9, 12 and 14. The pattern resembles the Node study, with a smaller gain on repeated calls.

**Safari.** At 16 KiB all eight eligible cases improve on repeated calls, and all eight retained blocks favor the adjustment in that phase. At 1 MiB repeated calls show a mixed result. The adjusted policy wins 23 of 36 cell medians, but the sum rises from 34.57 to 35.19 ms. Typical savings by rank are +8.4%, +0.1% and −2.9%. In the unfiltered sessions the rank mix is the same and the aggregate total changes direction between runs. Treat the total difference as uncertain. Safari's clock is coarser and its block estimates vary more. At 128 KiB both browsers benefit in both phases under both weightings. This test does not establish a universal multiplier or the exact location of the browser crossover. We did not time the fixed alternatives separately in these browsers.

## What counts as a first call?

The [worker](../../browser_map.js) compiles one Wasm module per block using default browser tiering. For each cell and policy, instantiate fresh module instances and prepare the circuit layouts. There are no sampler probes or warmup draws. The first timed call on each instance creates a sampler, estimates costs, selects a method, builds its table, draws the requested shots and returns a digest. Four subsequent calls reuse the same instance and layout and recreate the sampler and lookup each time. This is the first use of a prepared circuit. Page load, module compilation, instantiation, input parsing and layout construction are outside the timer. Code can be shared or optimized across instances. This does not measure a cold browser process or repeated draws from one retained table.

The [adapter](../../browser_call.rs) calls the same Rust scoring function as the native and Node benchmarks. Each interval times consecutive calls on six instances at rank nine and two at higher ranks, divided by the copy count to reduce timer quantization. The observed minimum positive clock ticks were 5 µs in Chrome and 20 µs in Safari. The interval includes the JS loop and Wasm call boundary. After timing we verify every returned digest, selected method and payload against the corresponding archived Node policy, and enforce the payload limit. The adjusted and original policies can choose different methods with different seeded streams. All **86,400 calls** across browsers, phases, sessions and controls matched their respective references. The portable linear-parity suite passed all 27 assertions under Node and the native benchmark worker rebuilt.

## Timing variability and reproduction

Each session has six blocks with fresh dedicated workers and randomized cell order. The leading policy alternates by block and round. The first session ran Chrome then Safari. The second reversed browser order and waited for visibility before starting each block. A page can still become hidden during a block. One Safari block in each session and one Chrome block in the second recorded a visibility flag. A portable test overlapped the final seconds of the last Chrome block in session two. For the main analysis we excluded flagged blocks and the [overlap](browser_exclusions.json), dropping the adjacent partner of each to preserve balanced policy order. This leaves eight blocks per browser, with eight first-call group averages and 32 repeated group averages per policy and cell. This filter was chosen after observing the interruptions. The [first](browser_pilot_summary.csv) and [second](browser_summary.csv) unfiltered sessions and [filtered cell medians](browser_clean_cells.csv) are available for sensitivity checks. Controls where no combined table fits differ by at most 1.1% in typical time in the filtered summaries. Block ranges describe variation, without assuming independent circuit samples.

Run from the readout directory with the [Node study dependencies](WASM.md). Build the module, then serve one session at a time. Open the printed loopback URL in the named browser. The page stores results through the temporary server, which exits after six blocks. Keep the tab visible until it reports completion. The first session used seed 37671 for ordering, the second 37771. Raw first-session data are [Chrome](chrome_pilot.json.gz) and [Safari](safari_pilot.json.gz). Second-session data are [Chrome](chrome.json.gz) and [Safari](safari.json.gz). To rerun in a disposable checkout, update the exclusions file for the new sessions (empty objects for each browser if there is no overlap). The report also filters recorded visibility flags. To reanalyze the archive, only run the report and plot commands.

```sh
out=$(mktemp -d)
python build_map_wasm.py "$out/map.wasm"
for browser in chrome safari; do
  python browser_map.py "$out/map.wasm" "latent/taguchi/${browser}_pilot.json.gz" 37671
done
for browser in safari chrome; do
  python browser_map.py "$out/map.wasm" "latent/taguchi/$browser.json.gz" 37771
done
python browser_report.py
python browser_plot.py
```
