# shared-record-admission

Code and derived data for **Credit Counter Limits for Sparse Graph Row Admission with Shared Records**.

The study asks how many nonnegative linear counters are needed to reproduce an admission predicate based on the union of shared records. It records integer rules, trade witnesses, exact finite-mask verification, refusal counts and sensitivity conditions. Bounds that do not meet are not exact counter dimensions. These finite enumerations do not estimate a production workload or application speed.

## Obtain inputs and verify the frozen study

Run from the repository root with Python 3.10 or newer. The download and verification steps use only the standard library. Internet is needed only for the first command; the remaining verification is offline. Choose new output directories for every run.

The relocated package was exercised with CPython 3.11.14; all Python files also pass the Python 3.10 grammar check. A separate Python 3.10 runtime run was not performed.

```sh
python -B fetch_inputs.py
python -B reproduce.py check
python -B reproduce.py audit ../admission-audit
python -B supplementary/verify_large.py ../admission-large-check
python -B supplementary/verify_search_results.py results/search ../admission-search-check
```

Expected checks:

- Primary audit: 576 conditions and 589,824 mask decisions; online verification: 130,200 incremental attempts and 49,152 Hunter decisions.
- Independent large-panel check: 41 panels, 246 reconstructed restrictions/backgrounds, 364 retained strongest-certificate trades, and 856 distinct full-panel request masks. It verifies recorded strongest witnesses, not unsaved weaker witnesses or search optimality.
- Independent enhanced-search check: 48 primary panels and 49,152 mask decisions. It independently verifies the complete two-trade graphs and saved certificates. It does not independently prove completion of the maximum-clique search traversal.
- Search records: 48 completed clique searches, no lower-bound improvement, 22 improved upper bounds, 16 to 21 closed intervals, and zero timeouts. The remaining 27 intervals are unresolved.

`check` validates `SHA256SUMS` and the four externally obtained matrix digests. `audit` runs the original independent audit and stateful interface tests, comparing scientific fields against frozen records. Output must be outside `study/`; using a sibling directory as above avoids altering the release. Do not use Python's `-O` flag: the archived implementation includes assertion-based checks.

## Optional recomputation and plots

Audits require no numerical packages. Full recompilation uses NumPy and SciPy; plotting uses Matplotlib and NumPy. `study/requirements-server.txt` records the exact numerical versions of the original environment, not universal minimum requirements. The archived run used CPython 3.12.3. Different solver versions may produce different valid coefficients for a nonunique linear program, and strict replay deliberately reports such changes.

```sh
python -m pip install numpy scipy matplotlib
python -B reproduce.py replay ../admission-replay
python -B supplementary/strong_search.py --self-test
python -B supplementary/strong_search.py --output ../admission-search-rerun
python -B supplementary/verify_search_results.py ../admission-search-rerun ../admission-rerun-check
python -B supplementary/describe_instances.py ../admission-description
python -B scripts/plot_results.py
python -B scripts/plot_supplement.py
python -B scripts/plot_manuscript_layout.py
```

The stronger-search schedule includes all 48 primary panels, with 30-second per-panel budgets for clique and upper-bound search and a five-second maximum per LP. It searches dimension bounds, not an exact dimension formulation. Its `--artifact-dir` option can point to another `study/` directory. The plotting programs overwrite their generated files in `figures/`, including vector PDFs, 400-dpi PNGs and source CSVs; regeneration may change plotting metadata/file digests, so run `check` on the untouched release before regenerating. Generated table snippets are plotting outputs, not a manuscript.

`plot_manuscript_layout.py` adds four neutral `compact_*` figure sets from existing public CSV/JSON sources: two one-by-four result panels, a shared-record/trade illustration and a horizontal certification workflow. It needs only NumPy and Matplotlib, with no TeX, raw matrix downloads or optimizer. These compact derivatives export vector PDFs and 220-dpi PNG previews; the earlier 400-dpi figures remain available. Scientific observations, bounds and witness values are unchanged. See `figures/compact_layout_notes.md` for full captions and interpretation limits.

## Contents and evidence

| Path | Contents |
|---|---|
| `study/admission/results.json.gz` | Original frozen 576-condition scientific records, integer rules, cliques and disjoint-safe-pair witnesses |
| `study/admission/large.json.gz` | Original 64-row records and retained strongest-restriction witnesses |
| `study/admission/{study_counter,audit,large,online}.py` | Original compiler, independent primary audit, restriction analysis and runtime API |
| `study/study.py` | Archived graph reader/order and shared helper (also contains the preceding scheduling study routines) |
| `study/admission/{protocol,large_protocol}.md` | Historical primary and large-panel protocols, unchanged |
| `study/admission/inputs/` | Source notice, download metadata and exact digests; no third-party archives in the release |
| `supplementary/` | Stronger search, independent large/search checkers, descriptive analysis and protocols |
| `results/search/` | Canonical enhanced-search results, per-panel evidence and run receipt |
| `results/description/` | Complete 48-panel structural descriptors and recorded retrospective contrast selection |
| `results/{large_verification,search_verification}/` | Archived independent verification results |
| `results/public_validation/` | Checks executed against this relocated public package |
| `figures/` | Plotting data, generated figures, table data and figure provenance |
| `release_provenance.json` | Public path/metadata transformations and historical digests |
| `SHA256SUMS` | SHA-256 of every distributed file except this manifest itself |

The large-panel sampling phrase in the historical protocol is ambiguous; `supplementary/protocol_clarification.md` supplies the implemented midpoint formula and records the ambiguity rather than changing the archived protocol. The illustrative panel pair and rank correlations are retrospective descriptions, not controlled comparisons or population inference. Scientific primary/large gzip files are byte-for-byte preserved; enhanced-search panel records are unchanged. Public relocation modifies only instructions, paths and explicit provenance metadata. See `RIGHTS.md` for the absence of a selected license and the third-party input boundary.
