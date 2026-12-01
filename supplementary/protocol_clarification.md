# Post-review clarification of the 64-row sampling implementation

The frozen `study/admission/large_protocol.md` is retained without changes. It states: “Select up to 12 panels by equal-index stratum midpoints, including the first eligible panel.” This document records what the released implementation actually does; it does not reconstruct or assert the original author's historical intention.

Let `N = floor(number_of_rows / 64)` and `K = min(N, 12)`. The implemented sampling frame contains all full, disjoint 64-row panels with zero-based indices `0, ..., N-1`. Panel 0 is eligible for selection. The selected indices are

`i_j = floor((2j + 1) N / (2K)),  j = 0, ..., K-1`.

Thus the frame includes the first eligible panel, but the midpoint formula does **not** force index 0 to appear in the selected sample. The current results and independent verifier follow this exact formula. Interpreting the frozen phrase as a mandatory inclusion of index 0 would disagree with the implementation for two of the four graphs. Whether that stronger interpretation was historically intended is unconfirmed. No panel has been replaced retrospectively, and this clarification must not be described as evidence that the historical wording was unambiguous.

| Graph | Full panels N | Selected K | First selected index | Index 0 selected? |
|---|---:|---:|---:|---|
| 1138_bus | 17 | 12 | 0 | Yes |
| USAir97 | 5 | 5 | 0 | Yes |
| bcsstk18 | 186 | 12 | 7 | No |
| ca-GrQc | 81 | 12 | 3 | No |

All selected indices are recorded in `results/large_verification/verification.json`. If mandatory first-panel inclusion is desired as an additional sensitivity experiment, it should receive a new explicit protocol and output, with the original sample and claims retained separately.

## Background-selection implementation

For each of six consecutive ten-row free blocks, outside positions are sorted by the SHA-256 digest of the original **zero-based** row ID encoded as decimal ASCII. For each prefix, the minimum occupancy is its own union and the maximum occupancy adds the whole free-block union. The selected prefix minimizes `abs(min_occupancy + max_occupancy - 2 * capacity)`, with a tie broken by the shorter prefix. The retained strongest restriction is the first block attaining the largest recorded lower bound. The independent verifier reconstructs all 246 background prefixes and checks this deterministic selection.

The archive retains lower bounds and prefix lengths for every restriction, and full trade witnesses for the strongest restriction per panel. The verifier certifies those retained strongest witnesses. It does not certify unsaved witnesses for the other local lower bounds or claim that the greedy search found all possible obstructions.

## Manuscript-ready wording

For a graph with N full 64-row panels, we used the sampling frame 0 through N−1 and selected K=min(N,12) panel indices i_j=floor((2j+1)N/(2K)), j=0,...,K−1. The first full panel was eligible but not forcibly selected. This statement specifies the released implementation. The archived protocol's phrase “including the first eligible panel” is retained, and its potentially stronger interpretation as mandatory inclusion is identified in the supplementary clarification rather than resolved by an unsupported claim about historical intent.
