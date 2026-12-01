# Stronger-search calibration protocol

Scope: an additional computational analysis of the already frozen shared-record admission primary cells. This protocol is written before running this calibration. It does not replace the historical experiment protocols. Its SHA-256 is recorded by the analysis script before any data-dependent search.

## Population and outcomes

Include **all 48 primary ten-row panels**, exactly the frozen cells with `order=rcm`, `warm=false`, and `quarter=2`, twelve panels from each of 1138_bus, USAir97, bcsstk18 and ca-GrQc. Process graphs in that order and panels in increasing archived index. Do not select cells by the size of their gaps, substitute panels, or drop trivial cases.

The purpose is to measure the sensitivity of the published bounds to stronger search. It is **not** a new solver for exact credit-counter dimension. A maximum clique in the complete two-trade incompatibility graph remains only a lower bound on dimension. A found verified conjunction remains only an upper bound unless it meets a certified lower bound.

Primary calibration outputs for every cell:

1. Frozen lower and upper counts.
2. Maximum-clique search lower bound, completion/timeout status, an upper bound on the graph clique number, visited-node count, and elapsed wall time.
3. Best independently verified integer conjunction found by the fixed deterministic search schedule, plus upper-stage completion/timeout status and elapsed wall time.
4. Before/after dimension-bound gaps and whether the interval is closed.
5. Complete witness clique, feasible pairs for its trades, integer rules, graph hash, and all-mask verification status.

Report all panels and all timeouts. Aggregate counts use the entire prescribed population. Do not present a timed-out incumbent as an exact maximum, or an upper rule count as the dimension without matching bounds.

## Input reconstruction and validation

Read only the frozen result archive and its four named original Matrix Market archives. Check each source archive against the embedded SHA-256. Reconstruct undirected off-diagonal nonzero support, add the row's own record, use the recorded primary row IDs, and enumerate all 1,024 masks. Check capacity `floor(full_union/2)`, feasible-mask count, all frozen integer-rule decisions, and the frozen clique before searching.

Construct the **complete same two-trade graph** as the original compiler: vertices are inclusion-minimal unsafe masks; an edge joins two vertices exactly when their summed incidence is the summed incidence of two feasible masks. Exhaustively partition their symmetric difference, retaining their intersection in both feasible masks. Graph construction occurs before the timed search stages and has its own recorded time.

## Stronger lower bound

Use bitset maximum-clique branch-and-bound with a greedy-color upper bound. A coloring of each candidate-induced graph bounds the number of vertices that can extend the current clique. Start from the verified frozen clique. Search deterministically, removing a vertex after its branch is explored. All branches are either searched or pruned by a valid coloring bound.

Allocate **30 wall-clock seconds per panel** to this stage. This is a bounded calibration budget for the complete 48-panel set, not an operational latency target. Check the deadline during recursive search. Record `complete` only when the full search returns normally. On timeout, retain the best verified clique and the conservative root coloring bound as an upper bound on graph clique number. Record the observed duration; cooperative deadline checks may incur a small scheduling/check overhead. A graph with no unsafe vertices has clique number zero but retains credit-dimension convention `d >= 1`.

## Stronger constructive upper bound

Start from the exact, verified frozen rules, so the reported upper bound can never be worse. Allocate **30 wall-clock seconds per panel** to the complete upper-search stage. Use the following six deterministic vertex orders, in this order:

1. Descending incompatibility degree, then ascending mask.
2. Ascending incompatibility degree, then ascending mask.
3. Ascending mask.
4. Descending mask.
5. Descending request cardinality, then descending degree, then ascending mask.
6. Ascending request cardinality, then descending degree, then ascending mask.

For each order, try first-fit grouping and then largest-compatible-group grouping. A group contains no pair joined by an incompatibility edge. Within each group, sort masks in ascending order before LP construction and deterministic recursive splitting. Lack of an edge does not assert separability.

For each group, use the same LP as the original study: minimize the sum of nonnegative row weights; accept every maximal feasible mask; reject each assigned unsafe mask with margin at least one. Use SciPy `linprog(method="highs")` with default tolerances and a per-call time limit equal to the smaller of five seconds and the remaining stage budget. Record package versions, statuses and timings. Solver infeasibility, numerical failure, timeout, or failed integer verification triggers deterministic recursive bisection. Singleton groups have the original exact indicator-rule fallback.

Multiply candidate weights by 10,000, round to integers, reset the budget to the maximum feasible score, verify assigned unsafe masks strictly exceed it, and divide coefficients/budget by their gcd. Deduplicate identical rules. Verify the complete candidate conjunction on all 1,024 masks before considering it. Keep the candidate with fewer rules; break count ties by fewer total unsigned coefficient/budget bits, then lexicographic rule order. These tie breaks are for deterministic retention and do not imply storage optimality.

Stop early only if the verified rule count meets the current dimension lower bound. Mark this `bounds_met`, rather than claiming all configurations ran. If the deadline interrupts a candidate, discard that incomplete candidate and retain the last fully verified incumbent. This budget constrains discovered upper bounds, not the universal validity of retained rules.

## Execution and evidence handling

- No network access, no input modification, no server connection by the script.
- Standard Python plus NumPy and SciPy; the exact clique procedure and validation use standard-library integer arithmetic.
- Set OMP/OpenBLAS/MKL/BLIS/NumExpr thread counts to one before importing numerical libraries. Record environment/package/platform details; server affinity may be imposed by the caller.
- Require a new output directory. Write a starting manifest containing this protocol's hash, script/input hashes, fixed budgets and all planned panel IDs before the first search.
- Append a full per-panel JSON record immediately after completion and flush it. On interruption, preserve the partial evidence and mark the run interrupted; a completed summary requires 48 records.
- Export final `results.json`, `summary.csv` and `receipt.json`. Include actual per-stage elapsed times, timeouts, LP outcomes, and whether exact occupancy/rules/trades passed verification.
- Timing is a calibration-run observation, not a microbenchmark or estimate of application speed. Package-dependent LP solutions can change which valid upper bound is found.

## Local correctness testing before the authorized server run

The script's `--self-test` mode checks exact clique results against brute force for every undirected graph on up to five vertices and several larger structured graphs; checks the timeout state; and tests graph/trade construction and integer conjunction verification on small synthetic footprint systems. The tests do not consume the 48-panel experimental set or report experimental calibration results. The archived calibration was run after code review; this public package can rerun it locally.

## Public-package metadata

This copy removes the internal manuscript identifier and updates execution instructions. All experimental rules, populations, budgets and stopping conditions are unchanged. The original pre-search protocol digest is recorded in `release_provenance.json`; this public copy has a different digest and must not be represented as the original byte sequence.
