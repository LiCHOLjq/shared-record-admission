# Supplementary figure captions and table notes

## search_bounds

**Caption.** Calibration of all 48 primary ten-row dimension intervals. Black diamonds show the unchanged certified lower bound; open grey circles show the original constructive upper bound; blue squares show the enhanced verified upper bound. The paired bounds are offset horizontally within a selected panel for visibility. All 48 maximum-clique searches on the complete two-trade graph terminated without timeout and confirmed the original clique numbers. Deterministic upper-bound restarts reduced the upper count on 22 panels and increased closed intervals from 16 to 21. Neither a graph clique optimum nor a constructive upper count is an exact dimension unless the bounds coincide. Selected-panel ordinals are 1–12; CSV files preserve archive indices. These are deterministic bounds, not confidence intervals.

## incidence_contrast

**Caption.** A retrospective descriptive comparison of ca-GrQc primary panels with archive indices 284 and 371. Columns are the eleven distinct nonempty record-incidence masks, sorted by their integer mask value; rows are the ten panel-row positions. A dark cell means that the row requires the records in that column's group, and a white cell means that it does not. Tick labels below columns give the number of records in the group, h_A, not the number of rows sharing one record. Both panels have eleven incidence groups and thirteen nonzero pair-overlap edges, yet their incidence patterns and multiplicities differ. The uncapped Hunter tree expression gives exact loads for 1,024/1,024 and 736/1,024 requests, respectively; the capped expression gives exact loads for 1,024/1,024 and 763/1,024. At capacities 11 and 13, their false refusals are 0/212 and 18/143 feasible requests. The pair was selected after inspection under the recorded rule: same graph, same incidence-group count and nonzero-overlap-pair count, opposite Hunter decision exactness, then smallest relative union-size difference. Other properties and capacities differ, so this is not a controlled or causal comparison.

## Aggregate search statistics

- Original median dimension-bound gap: 1.0; enhanced median gap: 1.0.
- Original sum of gaps over all 48 panels: 103; enhanced sum: 57.
- Original maximum gap: 11; enhanced maximum gap: 6.
- Upper improvements: 22/48; closed intervals: 16/48 to 21/48; 27 remain unresolved.
- Lower improvements: 0/48; exact maximum-clique searches completed: 48/48; timeouts: zero in both stages.
- This figure reuses completed server results. The plotting script runs no experiment, search or fit.

## Tables and source data

`generated_tables.tex` contains two self-contained table environments with labels `tab:graph_description` and `tab:search_calibration`. Graph degrees exclude self-loops; edge counts are unique undirected off-diagonal support pairs. The primary union and incidence-group ranges cover twelve cold-cache primary panels per graph. Graph and search table CSVs and `supplement_plot_statistics.json` retain unrounded values where appropriate.

The graph-description and contrast analyses are retrospective summaries of the existing inputs. Their role is descriptive explanation, not independent confirmation on new graphs. The upper-search data are a separately protocolled additional analysis and do not replace frozen historical results.
