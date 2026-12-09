# Full-circuit MPS sampling baseline

A single Apple silicon CPU process generated **1,000,000 independent pseudorandom draws from one normalized, bond-32 MPS approximation** to the 53-wire, 20-cycle seed-0 circuit. The XEB against the ideal 53-wire output is unknown. No ideal full-depth output probabilities were available to score this batch. [Run metadata](approx_sample_run.json)

| Measured quantity | Original run |
|---|---:|
| Source load and MPS preparation | 3.04 s |
| Generation and writing of all shots | 12.95 s |
| Total elapsed, including Python startup | 17.17 s |
| OS peak process RSS | 241.6 MiB |
| Output | 1,000,000 lines, 54,000,000 bytes |

The loader checked the SHA-256 of the published source and parsed it as data. The sampler applied all 2,833 single-wire and 430 two-wire gates in source order using double-precision complex matrices. The MPS wire order follows the source. Each nonlocal gate moves its left wire next to its right wire with adjacent SWAPs and restores the order afterward. Each adjacent split, including the 2,660 routing SWAPs, can truncate the Schmidt spectrum to 32 terms. The retained vector is renormalized. Across the run 2,461 splits discarded weight greater than 10⁻¹⁴. The largest single discarded weight was 0.265. Neither statistic supplies the achieved XEB. [Pinned circuit and loader](depth_reference.py)

After preparation the chain is in right-canonical form. At each site, each shot contracts its own sampled prefix with both possible next bits, draws a fresh PCG64 uniform, selects the branch in proportion to its squared norm, and normalizes that branch for the next site. Every shot is written in generation order. No rejection, ranking, reused measured prefixes, or access to reference amplitudes enters generation. The fixed seed makes the draw reproducible. [Sampler](approx_sample.py)

## Checks

On eight wires an untruncated run agreed with independent Cirq dense amplitudes to 2.14 × 10⁻¹⁵ absolute error, including a reverse-ordered distant CNOT. For a genuinely truncated bond-2 state the sequential Born probabilities agreed with a direct contraction of all 256 MPS amplitudes to 9.03 × 10⁻¹⁷. Across 32,768 sampled shots its largest absolute frequency error relative to that contracted state was 0.00182. [Control results](approx_sample_controls.json)

A separate **14-wire circuit** keeps each operation of the 81 source moments whose operands lie entirely among the first 14 wires in publication order. It has 714 single-wire and 85 two-wire gates. The dense reference and MPS state both fit, so each metric in the table sums over all 16,384 outputs without sampling error. The ideal distribution's self-XEB is 1.11673 for this instance. These reduced-circuit results do not score the 53-wire batch.

| Bond cap | Splits discarding > 10⁻¹⁴ weight | Expected linear XEB | Squared state overlap |
|---:|---:|---:|---:|
| 2 | 203 | 0.127857 | 0.0000400 |
| 8 | 164 | 0.107582 | 0.0003517 |
| 32 | 75 | 0.248318 | 0.0400372 |

## Reproduction

Use Python 3.13.2, Cirq Core 1.7.0 and NumPy 2.5.5. Supply the seed-0 circuit source with SHA-256 `560a0bfb071a7299f69d220e3a28f29f6a98480d91bcd1fc0cb7d99e78866359`. Run these commands in this directory. The output path must be new.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python approx_sample.py SOURCE.py --validate
python approx_sample.py SOURCE.py --output /tmp/sycamore-53-shots.txt \
  --cap 32 --seed 20261209 --shots 1000000 --batch 4096
wc -lc /tmp/sycamore-53-shots.txt
shasum -a 256 /tmp/sycamore-53-shots.txt
```

The archived digest for the q0-first ASCII bitstrings with LF line endings is `bfa67496e29b44128652a876169ff6a221d00c0d4b98419faf8f7f73a7bc0677`. A fresh process reproduced the file byte for byte in 17.28 seconds. A separate watchdog observed 1,160 RSS readings during the replay with a peak of 241.9 MiB. Matching the draw stream requires the same batch size and numerical implementation. The multi-megabyte shot file is outside the repository.

## Does moving wires less improve the approximation?

We compared three ways to apply the same gates to a bond-32 MPS. The baseline brings the two wires together and then restores their positions. A second method retains the new positions. The third considers where the wires meet and which output leg each wire occupies. It keeps eight candidate arrangements, scoring each by the number of routing SWAPs already used and the distances of the next eight interacting pairs, with nearer gates weighted more strongly. The score uses only the gate list. Samples are returned in publication wire order for every method. [Route planner](mps_routing.py)

| Full circuit, one million shots | Routing SWAPs | Splits discarding weight > 10⁻¹⁴ | Load, plan and prepare | Wall time | Peak RSS |
|---|---:|---:|---:|---:|---:|
| Restore positions | 2,660 | 2,461 | 3.02 s | 17.15 s | 247.0 MiB |
| Retain positions | 3,915 | 3,462 | 4.13 s | 18.26 s | 243.2 MiB |
| Plan positions | 1,861 | 1,908 | 2.99 s | 17.14 s | 243.3 MiB |

Each method ran once in a fresh process on the same host with the original gates, fixed seed, batch size and single-worker settings above. A watchdog checked process RSS against 4 GiB. Each output file passed independent width, line-count and checksum checks. The baseline reproduced the previously published shot digest. Timing differences at the hundredth of a second should be read as a tie. [Per-run measurements and checksums](routing_samples.json)

We also compared each approximate distribution with dense Cirq probabilities on **every** output of three reduced 20-cycle circuits. We retained the operations whose wires all lie inside each patch, keeping all 81 moments. The central patch covers original rows 3–6, columns 3–7. Values below are expected linear XEB without shot noise.

| Patch at bond 32 | Restore | Retain | Plan |
|---|---:|---:|---:|
| First 14 publication wires | 0.248318 | 0.319697 | 0.353914 |
| Last 14 publication wires | −0.011716 | −0.006132 | 0.022480 |
| Central 4 × 5 grid | −0.001421 | −0.000520 | 0.000172 |

On the central grid the planned schedule cut 600 routing SWAPs to 349, yet its squared state overlap was only 8.8 × 10⁻⁷. Large improvements on the first 14 wires do not predict performance on the central patch. Increasing the cap to 64 also changed which route had the higher XEB. The full sweep includes caps 8, 32 and 64, squared state overlap, total variation distance and ideal self-XEB for each patch. [Control results](routing_controls.json)

An independent full-depth comparison uses all 2²¹ amplitudes of the original circuit published with 32 specified output wires fixed to zero. This gives an exhaustive conditional score. Scoring the unrestricted million-shot streams still requires the ideal probabilities of their observed strings. [Published-slice comparison](published_slice.md)

To repeat the controls, run the commands below with the environment settings above. For a full run, add `--routing retain` or `--routing planned` to the sampling command and use a fresh output file for each route.

```sh
python -m unittest test_mps_routing
python approx_sample.py SOURCE.py --validate --routing planned
python routing_controls.py SOURCE.py
```
