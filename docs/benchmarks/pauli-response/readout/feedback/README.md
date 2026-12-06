# Does one blind correction improve the circuit?

5 December 2026 · One simulated feedback step on the [eight-offset echo](../README.md). Quantsim designs a measurement, receives 4,096 noisy bitstrings and suggests eight adjustments. Qulacs applies those adjustments to the physical pulse sequence and evaluates the original echo on independent shots. With 30–90 milliradian offsets, both panels gained about 0.62 percentage points against an independently sampled uncorrected control. Before readout noise, the expected number of failed returns fell from about 79 to five per 10,000 runs. Weak or absent offsets expose the cost of an unconditional adjustment.

![Independent noisy returns and exact circuit failures](feedback.png)

## What the estimator sees

The [shared fixture](../eight_offsets.py) prepares nine Bell pairs, applies 28 rotations on neighboring wires of the upper rail, and reverses the preparation. There are eight independent control slots. All occurrences of a slot share its total offset, distributed equally. The target is the all-zero output of the original 18-wire circuit. Its probability reveals the size of the circuit error even though the original measurement cannot determine the direction of each offset.

The [Rust benchmark worker](../worker_feedback.rs) receives the authored layout, slot count and budget. It calls RealReadout::design once and returns the basis gates, which the simulator appends for calibration only. For each trial the worker receives exactly 4,096 packed measurement outcomes through a pipe. It averages the eight signed scores from RealReadout::score and returns their negatives in radians. One joint setting covers all eight controls. The hidden offsets, magnitudes, cohort, random seed, flip rate and evaluation results stay in the [simulation process](../feedback_run.py). There is no training, clipping, noise compensation, line search or postselection. Each trial starts with a new hidden vector and no estimator history.

Qulacs 0.6.14 evolves all 18 wires with the hidden offsets for calibration. NumPy 2.4.6 draws full bitstrings and independently flips each bit with probability 1%. The controller adds each suggested adjustment to its corresponding physical slot and reruns the circuit. The evaluator removes the calibration basis gates. It draws 16,384 new shots for each of the uncorrected circuit, corrected circuit and a second uncorrected control (sham), with the same readout noise. Independent random streams indexed by trial and stage separate calibration, baseline, correction and control. None of the 49,152 evaluation shots per trial affects the correction. The calibration budget is 4,096 total, charged once per trial. The total experimental cost including all validation arms is 53,248 shots per trial. The before and sham distributions are identical by construction.

## Fresh measurements

Each panel covers all 256 sign patterns once with independent uniform magnitudes of 30–90 mrad per slot. Each also has 64 weak trials with magnitudes of 3–9 mrad and 64 trials with no offsets. Trial order is shuffled. The second panel uses fresh offsets and shot streams with the same protocol. We added it after the sham comparison in the first panel showed a small positive fluctuation. There was no retuning. The table gives mean all-zero rates on noisy shots and paired gains in percentage points. Intervals are percentile 95% bootstrap intervals from 10,000 resamples of whole trials per cohort, preserving the pairing. They describe variation across these simulated trials, with no hardware uncertainty.

| Offset magnitude | Panel | Trials | Before | After | After − before, pp [95% interval] | After − sham, pp [95% interval] |
|---|---|---:|---:|---:|---:|---:|
| 30–90 mrad | First | 256 | 82.764% | 83.439% | +0.676 [+0.620, +0.732] | +0.618 [+0.566, +0.670] |
| 3–9 mrad | First | 64 | 83.424% | 83.432% | +0.008 [-0.094, +0.108] | +0.002 [-0.102, +0.107] |
| Zero | First | 64 | 83.383% | 83.353% | -0.030 [-0.134, +0.074] | -0.078 [-0.177, +0.018] |
| 30–90 mrad | Repeat | 256 | 82.794% | 83.411% | +0.617 [+0.562, +0.671] | +0.614 [+0.561, +0.669] |
| 3–9 mrad | Repeat | 64 | 83.481% | 83.446% | -0.034 [-0.142, +0.074] | +0.025 [-0.075, +0.124] |
| Zero | Repeat | 64 | 83.456% | 83.378% | -0.078 [-0.174, +0.020] | -0.144 [-0.245, -0.047] |

In the nominal cohort, 238/256 and 233/256 individual trials recorded more noisy returns after correction than before. The sham-minus-before gains were +0.058 and +0.003 pp. The much larger corrected-minus-sham gains were +0.618 and +0.614 pp. With independent readout flips even a perfect echo returns the recorded all-zero string with probability 0.99¹⁸ = 83.45%. The corrected rates approach this ceiling. The adjustment targets the pulses and leaves readout noise intact.

## What improved inside the circuit?

Only the evaluator accesses the exact state. In the nominal panels the mean ideal return probability rose from 99.209% and 99.215% to 99.950% in both. This removes 93.7% and 93.6% of the initial echo failure probability. Every one of the 512 nominal trials improved in the exact calculation. The pooled RMS of the eight residual offsets within each panel fell from about 63 to 16 mrad. This measures return of the specified prepared state. It is not a general gate fidelity benchmark.

The exact return worsened in every weak and zero trial across both panels. For weak offsets the mean ideal failure probability rose from about 0.008% to 0.044–0.049%. For zero offsets it rose from zero to 0.046–0.049%. At zero a signed parity has unit variance, so the standard deviation of its mean over 4,096 independent shots is 1/64, or 15.625 mrad in the linearized angle estimate. The observed residual RMS for the zero controls was 15.20 and 15.61 mrad. For small angles the failure probability is approximately the sum of squared residuals divided by four because the single-edge error states are orthogonal. At zero the expected leading cost of correcting all eight noisy estimates is therefore 8/(4 × 4096), about 4.88 failures per 10,000. The noisy before-versus-after intervals for the weak and zero cohorts span zero. The exact diagnostic resolves the small degradation hidden by sampling variation.

The test assumes stable offsets with a known generator and additive unit response to a commanded angle. It includes readout flips and finite shots. Drift, other coherent errors, imperfect basis gates and hardware actuation are outside this model. The next useful test is a decision to abstain when the joint signal is consistent with shot noise. Set that criterion before evaluating fresh mixed vectors with some inactive slots. No such guard is used here.

## Checks and reproduction

The [first trials](trials.csv) and [repeat trials](trials_repeat.csv) contain the hidden vectors and corrections disclosed only for analysis, fresh return counts, exact ideal and noisy probabilities, and reference errors. [First summary](summary.csv) · [Repeat summary](summary_repeat.csv). Qulacs ideal return probabilities agree with the independent 256-component ordered Pauli product calculation within 2.78 × 10⁻¹⁵ across all arms. The [report](../feedback_report.py) checks budgets, cohort construction, the score lattice, baseline/sham identity and aggregate sampled counts against the exact probabilities. The earlier blind sign study reproduced its archived CSV byte for byte after sharing the fixture. All 18 native and 18 portable real-readout assertions passed. The feedback loop is an experiment in the benchmark worker. The production core and browser are unchanged.

From the readout directory use the [parent build prerequisites](../../README.md), Qulacs and NumPy for the experiment and Matplotlib for the figure. For one numerical thread run the following in a disposable checkout. The two simulation commands overwrite the trial CSVs. The report and plot can run directly on the archive.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$(mktemp -d)
python build.py "$out"
python feedback_run.py "$out/worker" 47901 > feedback/trials.csv
python feedback_run.py "$out/worker" 47911 > feedback/trials_repeat.csv
python feedback_report.py
python feedback_plot.py
```
