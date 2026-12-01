"""Post-review descriptive analysis of four graphs and 48 primary ten-row panels.

Standard library only. Original inputs and frozen results are read without edits.
Rank correlations are descriptive, tied ranks averaged; no p-values or causal claims.
"""
from __future__ import annotations

import argparse
import gzip
import itertools
import json
import math
import platform
import statistics
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from verify_large import ADMISSION, deterministic_rcm, digest, load_graph, require, write_csv


def summary(values, prefix):
    require(bool(values), "summary needs observations")
    return {f"{prefix}_min": min(values), f"{prefix}_median": statistics.median(values),
            f"{prefix}_mean": statistics.mean(values), f"{prefix}_max": max(values)}


def mean_ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    start = 0
    while start < len(order):
        stop = start + 1
        while stop < len(order) and values[order[stop]] == values[order[start]]:
            stop += 1
        mean = (start + 1 + stop) / 2
        for i in order[start:stop]:
            ranks[i] = mean
        start = stop
    return ranks


def spearman(xs, ys):
    require(len(xs) == len(ys), "correlation length mismatch")
    if len(xs) < 2:
        return None
    x, y = mean_ranks(xs), mean_ranks(ys)
    xm, ym = statistics.mean(x), statistics.mean(y)
    xx = sum((v-xm)**2 for v in x)
    yy = sum((v-ym)**2 for v in y)
    if xx == 0 or yy == 0:
        return None
    return sum((a-xm)*(b-ym) for a, b in zip(x, y)) / math.sqrt(xx*yy)


def hunter_cost(mask, sizes, overlaps, union_size, uncapped=False):
    """Independent maximum-spanning-tree evaluation using Prim's algorithm."""
    selected = [i for i in range(len(sizes)) if mask >> i & 1]
    if not selected:
        return 0
    reached = {selected[0]}
    missing = set(selected[1:])
    overlap_total = 0
    while missing:
        weight, next_vertex = max((overlaps[a][b], b) for a in reached for b in missing)
        overlap_total += weight
        reached.add(next_vertex)
        missing.remove(next_vertex)
    value = sum(sizes[i] for i in selected) - overlap_total
    return value if uncapped else min(union_size, value)


def describe(admission):
    admission = Path(admission)
    frozen_path = admission / "results.json.gz"
    frozen = json.loads(gzip.decompress(frozen_path.read_bytes()))
    graphs, panels, detail_records = [], [], []
    inputs = {"results.json.gz": digest(frozen_path)}
    masks_checked = 0
    for filename, source in frozen["sources"].items():
        path = admission / "inputs" / filename
        inputs[f"inputs/{filename}"] = digest(path)
        require(inputs[f"inputs/{filename}"] == source["sha256"], "matrix digest mismatch")
        adjacency, all_footprints, metadata = load_graph(path)
        order = deterministic_rcm(adjacency)
        degrees = [len(row) for row in adjacency]
        primary = [row for row in source["rows"] if row["order"] == "rcm" and not row["warm"] and row["quarter"] == 2]
        require(len(primary) == 12, "expected twelve primary panels per graph")
        n = len(adjacency)
        graph = {"graph": filename, "n": n, "undirected_edges": sum(degrees)//2,
                 "isolated_vertices": sum(d == 0 for d in degrees), **metadata,
                 **summary(degrees, "degree"), **summary([d+1 for d in degrees], "closed_footprint")}
        graphs.append(graph)
        expected_indices = [1 + (2*j+1)*(n//10-1)//24 for j in range(12)]
        require([row["index"] for row in primary] == expected_indices, "primary panel selection mismatch")
        for ordinal, row in enumerate(primary, 1):
            ids = row["panel"]
            require(ids == order[10*row["index"]:10*(row["index"]+1)], "primary RCM IDs differ")
            footprints = [all_footprints[i] for i in ids]
            sizes = [len(f) for f in footprints]
            all_records = set().union(*footprints)
            union_size = len(all_records)
            histogram = Counter(sum(1 << i for i, f in enumerate(footprints) if record in f) for record in all_records)
            multiplicity = Counter()
            for incidence, count in histogram.items():
                multiplicity[incidence.bit_count()] += count
            multiplicities = [mask.bit_count() for mask, count in histogram.items() for _ in range(count)]
            pairs = list(itertools.combinations(range(10), 2))
            overlaps = [[len(a & b) for b in footprints] for a in footprints]
            pair_counts = [overlaps[i][j] for i, j in pairs]
            jaccards = [overlaps[i][j]/len(footprints[i] | footprints[j]) for i, j in pairs]
            capacity = row["capacity"]
            require(capacity == union_size//2, "primary capacity differs")
            exact = [sum(count for incidence, count in histogram.items() if incidence & mask) for mask in range(1024)]
            safe = [value <= capacity for value in exact]
            feasible = sum(safe)
            additive_refusals = hunter_refusals = 0
            raw_exact = capped_exact = raw_max_excess = capped_max_excess = 0
            rules = row["rules"]
            require(len(rules) == row["upper"] and all(len(rule) == 11 and all(type(v) is int and v >= 0 for v in rule)
                                                        for rule in rules), "invalid frozen counter rules")
            for mask, feasible_mask in enumerate(safe):
                additive = min(union_size, sum(sizes[i] for i in range(10) if mask >> i & 1))
                raw_tree = hunter_cost(mask, sizes, overlaps, union_size, uncapped=True)
                tree = min(union_size, raw_tree)
                require(exact[mask] <= tree <= additive, "union upper-bound inequality fails")
                raw_exact += raw_tree == exact[mask]
                capped_exact += tree == exact[mask]
                raw_max_excess = max(raw_max_excess, raw_tree-exact[mask])
                capped_max_excess = max(capped_max_excess, tree-exact[mask])
                admitted = all(sum(rule[i] for i in range(10) if mask >> i & 1) <= rule[-1] for rule in rules)
                require(admitted == feasible_mask, "integer conjunction differs from exact labels")
                additive_refusals += feasible_mask and additive > capacity
                hunter_refusals += feasible_mask and tree > capacity
            require((feasible, additive_refusals, hunter_refusals) ==
                    (row["safe"], row["additive_false_reject"], row["tree_false_reject"]), "frozen comparator counts differ")
            masks_checked += 1024
            trades = row["disjoint_safe_trades"]
            used_feasible = set()
            for u, v, p, q in trades:
                require(all(type(mask) is int and 0 <= mask < 1024 for mask in (u,v,p,q)), "invalid primary trade mask")
                require(not safe[u] and not safe[v] and safe[p] and safe[q], "primary trade label fails")
                require(all(((u>>i)&1)+((v>>i)&1) == ((p>>i)&1)+((q>>i)&1) for i in range(10)), "primary trade equality fails")
                require(p != q and p not in used_feasible and q not in used_feasible, "refusal trade pairs are not disjoint")
                used_feasible.update((p,q))
            expected_pairs = set(itertools.combinations(sorted(row["clique"]), 2))
            actual_pairs = set()
            for u, v, p, q in row["trades"]:
                require(all(0 <= mask < 1024 for mask in (u,v,p,q)), "invalid clique trade mask")
                require(not safe[u] and not safe[v] and safe[p] and safe[q], "clique trade label fails")
                require(all(((u>>i)&1)+((v>>i)&1) == ((p>>i)&1)+((q>>i)&1) for i in range(10)), "clique trade equality fails")
                require((u,v) not in actual_pairs, "duplicate clique pair")
                actual_pairs.add((u,v))
            require(actual_pairs == expected_pairs and row["lower"] == max(1,len(row["clique"])), "incomplete primary clique certificate")
            laminar = all(not (footprints[i] & footprints[j]) or footprints[i] <= footprints[j]
                          or footprints[j] <= footprints[i] for i,j in pairs)
            require(not laminar or raw_exact == 1024, "laminar sufficient condition failed")
            coeffs = [value for rule in rules for value in rule[:-1]]
            thresholds = [rule[-1] for rule in rules]
            all_parameters = coeffs + thresholds
            word_bits = max(1, max(all_parameters).bit_length())
            item = {"graph": filename, "selection_ordinal": ordinal, "panel_index": row["index"],
                    "graph_n": n, "graph_edges": graph["undirected_edges"],
                    **summary([degrees[i] for i in ids], "selected_degree"),
                    "full_union": union_size, "capacity": capacity,
                    **summary(sizes, "singleton_footprint"),
                    "sum_singleton_footprints": sum(sizes), "duplication_factor": sum(sizes)/union_size,
                    **summary(multiplicities, "record_multiplicity"),
                    "shared_records": sum(count for k, count in multiplicity.items() if k >= 2),
                    "shared_record_fraction": sum(count for k, count in multiplicity.items() if k >= 2)/union_size,
                    "incidence_histogram_buckets": len(histogram),
                    **summary(pair_counts, "pair_overlap"), "nonzero_overlap_pairs": sum(x > 0 for x in pair_counts),
                    "overlap_graph_edge_density": sum(x > 0 for x in pair_counts)/45,
                    **summary(jaccards, "pair_jaccard"),
                    "laminar_footprints": laminar,
                    "uncapped_hunter_exact_load_masks": raw_exact, "uncapped_hunter_exact_load_fraction": raw_exact/1024,
                    "uncapped_hunter_max_excess_records": raw_max_excess,
                    "capped_hunter_exact_load_masks": capped_exact, "capped_hunter_exact_load_fraction": capped_exact/1024,
                    "capped_hunter_max_excess_records": capped_max_excess,
                    "lower": row["lower"], "upper": row["upper"], "dimension_gap": row["upper"]-row["lower"],
                    "feasible_requests": feasible, "feasible_fraction": feasible/1024,
                    "trade_refusal_lower": len(trades), "trade_refusal_lower_rate": len(trades)/feasible,
                    "additive_refusals": additive_refusals, "additive_refusal_rate": additive_refusals/feasible,
                    "hunter_refusals": hunter_refusals, "hunter_refusal_rate": hunter_refusals/feasible,
                    "counter_rules": len(rules), "weight_parameters": len(coeffs),
                    "nonzero_weights": sum(value != 0 for value in coeffs),
                    "max_weight": max(coeffs), "max_weight_unsigned_bits": max(1,max(coeffs).bit_length()),
                    "max_threshold": max(thresholds), "max_threshold_unsigned_bits": max(1,max(thresholds).bit_length()),
                    "max_parameter_unsigned_bits": word_bits,
                    "packed_uniform_parameter_payload_bits": len(all_parameters)*word_bits,
                    "active_row_mask_bits": 10}
            panels.append(item)
            detail_records.append({"graph": filename, "panel_index": row["index"], "original_zero_based_row_ids": ids,
                                   "record_multiplicity_counts": dict(sorted(multiplicity.items())),
                                   "incidence_histogram": {str(k): v for k, v in sorted(histogram.items())},
                                   "pair_overlap_matrix": overlaps})
    require(len(graphs) == 4 and len(panels) == 48 and masks_checked == 49152, "incorrect primary sample size")
    feature_pairs = [("duplication_factor", "lower"), ("incidence_histogram_buckets", "lower"),
                     ("pair_jaccard_mean", "hunter_refusal_rate")]
    correlations = []
    groups = [("pooled_48", panels)] + [(graph["graph"], [p for p in panels if p["graph"] == graph["graph"]]) for graph in graphs]
    for group, rows in groups:
        for feature, outcome in feature_pairs:
            correlations.append({"group": group, "n_panels": len(rows), "feature": feature, "outcome": outcome,
                                 "spearman_rho": spearman([p[feature] for p in rows], [p[outcome] for p in rows]),
                                 "interpretation": "post-review descriptive; no p-value, causality, or population inference"})
    contrast_candidates = [(abs(a["full_union"]-b["full_union"])/max(a["full_union"],b["full_union"]),a,b)
                           for a,b in itertools.combinations(panels,2)
                           if a["graph"] == b["graph"] and a["incidence_histogram_buckets"] == b["incidence_histogram_buckets"]
                           and a["nonzero_overlap_pairs"] == b["nonzero_overlap_pairs"]
                           and (a["hunter_refusals"] == 0) != (b["hunter_refusals"] == 0)]
    contrasts = []
    if contrast_candidates:
        score, a, b = min(contrast_candidates, key=lambda x: (x[0],x[1]["graph"],x[1]["panel_index"],x[2]["panel_index"]))
        contrasts.append({"selection": "Post-review illustrative pair: same graph, same incidence bucket count, same number of nonzero overlap pairs, opposite Hunter decision exactness; minimize relative union-size difference.",
                          "relative_union_difference": score, "panel_a": a, "panel_b": b,
                          "interpretation": "Descriptive contrast only; other features and capacities differ, so this is not a causal matched experiment."})
    manifest = {"analysis_status": "post_review_exploratory", "completed_utc": datetime.now(timezone.utc).isoformat(),
                "python": platform.python_version(), "script_sha256": digest(__file__),
                "support_module_sha256": digest(Path(__file__).with_name("verify_large.py")),
                "input_sha256": inputs, "graphs": 4, "primary_panels": 48, "independently_recomputed_masks": masks_checked,
                "totals": {field: sum(row[field] for row in panels) for field in
                           ("feasible_requests", "trade_refusal_lower", "additive_refusals", "hunter_refusals")},
                "definitions": {
                    "degree": "Symmetrized, nonzero off-diagonal neighbors; self record excluded from degree.",
                    "full_union": "Distinct records in the union of ten cold-cache closed-neighborhood footprints.",
                    "record_multiplicity": "Number of selected rows requiring each record, counted over unique records.",
                    "duplication_factor": "Sum of ten singleton footprint sizes divided by full_union; equals mean record multiplicity.",
                    "incidence_histogram_buckets": "Number of distinct nonempty ten-row incidence masks with positive record count.",
                    "pair_overlap": "Intersection size across all45 unordered row pairs, including zero overlaps.",
                    "pair_jaccard": "Intersection/union across all45 unordered pairs.",
                    "overlap_graph_edge_density": "Fraction of all45 unordered row pairs with nonempty overlap; overlap magnitudes also reported separately.",
                    "laminar_footprints": "Every row pair has disjoint footprints, or one footprint is a subset of the other.",
                    "hunter_exact_load": "Occupancy equality evaluated on all1024 masks, distinct from binary admission equality at capacity.",
                    "refusal_rates": "Conditional on feasible masks in each primary panel; trade rate is a lower bound.",
                    "coefficient_bits": "Unsigned integer magnitude bit length with zero assigned one bit; weights and thresholds reported separately.",
                    "packed_uniform_parameter_payload_bits": "Number of weights plus thresholds times largest unsigned bit width. Idealized payload only, not Python object memory, runtime state, array headers, or observed storage.",
                    "rank_correlations": "Pearson correlation of mean ranks for ties; null if either rank vector is constant. Three chosen exploratory relations, reported pooled and separately for each graph; no significance tests."},
                "limitations": ["Four graphs and deterministic selections do not support population-level estimates.",
                                "Pooled correlations can reflect graph identity and other confounding.",
                                "The lower-bound outcome includes heuristic search strength and is not exact dimension on unresolved panels.",
                                "Input hashes establish consistency with frozen records, not external authenticity.",
                                "No new graph sampling, new cache condition, new budget, or new scientific hypothesis test is performed."]}
    return manifest, graphs, panels, detail_records, correlations, contrasts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new output directory")
    parser.add_argument("--admission", type=Path, default=ADMISSION)
    args = parser.parse_args()
    require(not args.output.exists(), "output directory exists; use a new directory")
    manifest, graphs, panels, details, correlations, contrasts = describe(args.admission)
    args.output.mkdir(parents=True, exist_ok=False)
    for filename, data in [("manifest.json", manifest), ("graphs.json", graphs), ("panels.json", panels),
                           ("panel_details.json", details), ("rank_correlations.json", correlations),
                           ("illustrative_contrast.json", contrasts)]:
        (args.output / filename).write_text(json.dumps(data, indent=2), encoding="utf-8")
    for filename, data in [("graphs.csv", graphs), ("panels.csv", panels), ("rank_correlations.csv", correlations)]:
        write_csv(args.output / filename, data)
    print(json.dumps({"status": "PASS", "graphs": len(graphs), "panels": len(panels),
                      "masks": manifest["independently_recomputed_masks"], "totals": manifest["totals"]}))


if __name__ == "__main__":
    main()
