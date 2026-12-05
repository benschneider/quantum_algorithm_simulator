# Replaying the block planner comparisons

Use disposable copies containing the current core and benchmark scripts. The reverse patches below change the solver only. To replay a row, first apply the patches in earlier rows, from top to bottom, to both copies. This restores that experiment's candidate. Apply the row's own reverse patch to the baseline copy only. Run `git apply` from the root of each copy. Each experiment links to its driver and build instructions. Instrumentation belongs in a separate copy of the indicated build.

| Experiment, newest first | Reverse patch |
|---|---|
| [Reusing search decisions](repeated-blocks.md) | [repeated-blocks-baseline.patch](repeated-blocks-baseline.patch) |
| [Fixing internal tensor indices](pinned-axes.md) | [pinned-axes-baseline.patch](pinned-axes-baseline.patch) |
| [Counting projected addresses](projection-counts.md) | [projection-counts-baseline.patch](projection-counts-baseline.patch) |
| [Sharing the planning allowance](search-budget.md) | [search-budget-baseline.patch](search-budget-baseline.patch) |
| [Tracing requested output bits](output-boundary.md) | [output-boundary-baseline.patch](output-boundary-baseline.patch) |
| [Tracking endpoints and reusing structural failures](../dense-crossover/order-search.md) | [order-search-baseline.patch](../dense-crossover/order-search-baseline.patch) |
