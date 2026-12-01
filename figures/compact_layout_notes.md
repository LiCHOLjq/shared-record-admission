# Compact manuscript layouts

Rebuild from the repository root with `python -B scripts/plot_manuscript_layout.py`. Only the public `search_bounds.csv`, `large_bounds.csv` and `shared_records_example.json` files are consumed. No optimization, resampling, graph reconstruction or new experiment is performed. The previous plots and scientific results remain unchanged.

All four derivatives have vector PDF exports and 220-dpi PNG previews. Their provenance files record the actual input and script hashes. The two result plots are 7.1 by 2.55 inches with four graph panels in one horizontal row. X tick labels are thinned for space, but every observation is plotted. All figures retain their original scientific meanings and caveats.

## compact_search_bounds

Original and enhanced bounds for all 48 primary panels. The lower bounds are unchanged and are the maximum-clique values from the completed searches on the specified two-trade graphs. Original and enhanced upper bounds are shown separately; only a matching lower and upper value proves exact counter dimension. The calibration improves 22 upper bounds and resolves 21 dimensions, compared with 16 originally. Panel numbers denote within-graph selection order. These are deterministic certificate intervals, not confidence intervals or runtime comparisons. A maximum clique alone does not establish counter dimension.

Black diamonds denote lower bounds, open gray circles original upper bounds, and blue squares enhanced upper bounds. Horizontal offsets distinguish coincident markers; they do not change panel identity. `compact_search_bounds.csv` is an unchanged copy of `search_bounds.csv`.

## compact_large_bounds

Lower bounds transferred to 41 selected 64-row panels (RCM order, cold cache, half-union capacity). Each marker is the strongest certificate from six ten-row restrictions. The dashed threshold at two excludes a single counter. US Air has only five full 64-row panels. A bound of one leaves single-counter feasibility unresolved; no local constructive upper bound transfers to the full predicate. These points are certified lower bounds, not exact dimensions.

All 41 values and their numeric labels are retained. US Air has five points on the common 1–12 horizontal scale; the unused positions are not missing observations or zeros. `compact_large_bounds.csv` is an unchanged copy of `large_bounds.csv`.

## compact_shared_records_trade

Shared records and a four-request obstruction. (a) An illustrative two-row footprint counts two shared records twice under independent charges. This is a schematic, not an experimental observation. (b) A verified US Air example from archive panel index 5 (zero-based), the second selected primary panel. Columns 4, 5, 6 and 9 are one-based row positions. The unsafe requests U and V and feasible requests P and Q have equal summed incidence but different occupancies at B = 16. Their exact loads remain 19, 18, 16 and 14.

`shared_records_example.json` retains the recorded example and original primary-result digest with its source path normalized to this public repository. The generated `compact_shared_records_trade.source.json` is its rendering-side copy.

## compact_certificate_workflow

Workflow for exact finite-domain certification. Exact record unions provide the request labels. Trade witnesses and integer rules bound the required counter count from below and above, respectively; overlap-based gates provide decision comparators. The independent verifier reconstructs the labels and checks the certificates and rules. LP denotes linear programming; API denotes the application programming interface.

The horizontal arrangement preserves all stages and concepts. It is an explanatory diagram, not measured performance or a new experimental observation. The generated source JSON records the retained stage order and concepts. No manuscript source or typesetting tool is needed to reproduce it.
