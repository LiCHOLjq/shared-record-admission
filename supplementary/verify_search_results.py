"""Independent standard-library verification of saved stronger-search certificates.

Does not import strong_search or any frozen study module. Reconstructs exact
labels, boundary requests, and the complete pair-trade incompatibility graph.
Verifies lower-bound witnesses and exact integer conjunctions, not optimality
of the searcher's maximum-clique claim or exhaustive completion of LP restarts.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import itertools
import json
import platform
import statistics
from datetime import datetime, timezone
from pathlib import Path

from verify_large import ADMISSION, deterministic_rcm, digest, load_graph, require, write_csv


def verify_panel(result, frozen, all_footprints):
    tag = f"{result['graph']}:index={result['index']}"
    require(result["index"] == frozen["index"] and result["panel"] == frozen["panel"], f"panel identity differs: {tag}")
    require(result["frozen_lower"] == frozen["lower"] and result["frozen_upper"] == frozen["upper"], "frozen bounds differ")
    footprints = [all_footprints[i] for i in result["panel"]]
    require(len(footprints) == 10, "ten-row panel required")
    loads = []
    for mask in range(1024):
        needed = set()
        for i in range(10):
            if mask >> i & 1:
                needed.update(footprints[i])
        loads.append(len(needed))
    capacity = loads[-1] // 2
    require(capacity == result["capacity"] == frozen["capacity"], f"capacity mismatch: {tag}")
    safe = [value <= capacity for value in loads]
    require(sum(safe) == result["safe_masks"] == frozen["safe"], f"safe count mismatch: {tag}")
    minimal = [m for m in range(1024) if not safe[m] and
               all(safe[m ^ (1 << i)] for i in range(10) if m >> i & 1)]
    maximal = [m for m in range(1024) if safe[m] and
               all(not safe[m | (1 << i)] for i in range(10) if not m >> i & 1)]
    require(len(minimal) == result["minimal_unsafe_count"] and len(maximal) == result["maximal_feasible_count"],
            f"boundary count mismatch: {tag}")
    # A distinct construction from partitioning U xor V: index feasible-pair
    # incidence signatures, then check every pair of minimal unsafe masks.
    feasible = [m for m in range(1024) if safe[m]]
    signatures = {(p & q, p | q) for p, q in itertools.combinations(feasible, 2)}
    adjacency = [0] * len(minimal)
    for i, j in itertools.combinations(range(len(minimal)), 2):
        if (minimal[i] & minimal[j], minimal[i] | minimal[j]) in signatures:
            adjacency[i] |= 1 << j
            adjacency[j] |= 1 << i
    payload = result["incompatibility_graph"]
    require(payload["vertices"] == minimal, f"incompatibility vertex list differs: {tag}")
    require([int(v) for v in payload["adjacency_decimal"]] == adjacency, f"incompatibility graph differs: {tag}")
    require(hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest() == result["graph_sha256"], "graph payload hash mismatch")
    edges = sum(x.bit_count() for x in adjacency)//2
    require(edges == result["graph_edges"], "incompatibility edge count mismatch")
    clique = result["clique_masks"]
    require(len(clique) == len(set(clique)) and all(mask in minimal for mask in clique), f"invalid clique masks: {tag}")
    expected_pairs = set(itertools.combinations(sorted(clique), 2))
    actual_pairs = set()
    for trade in result["clique_trades"]:
        require(len(trade) == 4 and all(type(m) is int and 0 <= m < 1024 for m in trade), "invalid new trade")
        u, v, p, q = trade
        require(not safe[u] and not safe[v] and safe[p] and safe[q], f"trade labels fail: {tag}")
        require(all(((u>>i)&1)+((v>>i)&1) == ((p>>i)&1)+((q>>i)&1) for i in range(10)), f"trade incidence fails: {tag}")
        pair = tuple(sorted((u,v)))
        require(pair not in actual_pairs, f"duplicate clique pair: {tag}")
        actual_pairs.add(pair)
    require(actual_pairs == expected_pairs, f"incomplete clique trades: {tag}")
    lower = max(1,len(clique))
    require(lower == result["dimension_lower"], f"new lower does not match clique: {tag}")
    lower_search = result["lower_search"]
    require(all(type(i) is int and 0 <= i < len(minimal) for i in lower_search["clique_vertices"]), "invalid search clique indices")
    require([minimal[i] for i in lower_search["clique_vertices"]] == clique, "search clique indices do not map to saved masks")
    require(lower_search["graph_clique_lower"] == len(clique), "search clique lower mismatch")
    require(lower_search["graph_clique_upper"] >= len(clique), "reported graph upper below verified clique")
    # Deliberately do not infer maximum-clique optimality from 'complete'.
    # It remains a solver-reported termination claim, separate from witnesses.
    for label, rules in (("frozen", frozen["rules"]), ("new", result["upper_search"]["rules"])):
        require(bool(rules), f"empty {label} conjunction")
        for rule in rules:
            require(len(rule) == 11 and all(type(value) is int and value >= 0 for value in rule), f"invalid {label} integer rule")
        for mask in range(1024):
            decision = all(sum(rule[i] for i in range(10) if mask >> i & 1) <= rule[-1] for rule in rules)
            require(decision == safe[mask], f"{label} conjunction wrong at {tag}, mask={mask}")
    upper = len(result["upper_search"]["rules"])
    require(upper == result["dimension_upper"] == result["upper_search"]["upper"], "new upper count differs")
    require(frozen["lower"] <= lower <= upper <= frozen["upper"], "invalid improvement ordering")
    require(result["dimension_exact"] == (lower == upper), "dimension exactness flag differs")
    require(result["initial_gap"] == frozen["upper"]-frozen["lower"] and result["final_gap"] == upper-lower, "gap mismatch")
    return {"graph": result["graph"], "panel_index": result["index"], "capacity": capacity,
            "feasible_masks": sum(safe), "minimal_unsafe": len(minimal), "maximal_feasible": len(maximal),
            "verified_incompatibility_edges": edges, "verified_clique_trades": len(actual_pairs),
            "frozen_lower": frozen["lower"], "frozen_upper": frozen["upper"],
            "verified_lower": lower, "verified_upper": upper, "initial_gap": frozen["upper"]-frozen["lower"],
            "final_gap": upper-lower, "dimension_exact_by_matching_certificates": lower == upper,
            "searcher_reported_clique_status": lower_search["status"],
            "searcher_reported_maximum_proved": lower_search["maximum_proved"]}


def verify(search_dir, admission):
    search_dir, admission = Path(search_dir), Path(admission)
    result_path = search_dir / "results.json"
    require(result_path.is_file(), "complete saved results.json is not available yet")
    saved = json.loads(result_path.read_text(encoding="utf-8"))
    manifest = json.loads((search_dir / "manifest.json").read_text(encoding="utf-8"))
    receipt = json.loads((search_dir / "receipt.json").read_text(encoding="utf-8"))
    require(manifest["status"] == receipt["status"] == "complete", "saved run is not complete")
    require(saved["protocol_sha256"] == manifest["protocol_sha256"] == receipt["protocol_sha256"], "protocol hashes differ")
    protocol_path = Path(__file__).with_name("protocol_search.md")
    require(protocol_path.is_file() and digest(protocol_path) == saved["protocol_sha256"], "local frozen search protocol hash differs")
    for filename, expected in receipt["outputs"].items():
        require(filename in {"results.json", "summary.csv", "panels.jsonl"}, "unexpected receipt path")
        require(digest(search_dir / filename) == expected, f"server output hash differs: {filename}")
    require([json.loads(line) for line in (search_dir / "panels.jsonl").read_text(encoding="utf-8").splitlines()] == saved["panels"],
            "incremental JSONL differs from final results")
    frozen_path = admission / "results.json.gz"
    frozen = json.loads(gzip.decompress(frozen_path.read_bytes()))
    expected_records = {(graph,row["index"]): row for graph, source in frozen["sources"].items()
                        for row in source["rows"] if row["order"] == "rcm" and not row["warm"] and row["quarter"] == 2}
    require(len(expected_records) == 48, "frozen primary panel set is not 48")
    keys = [(r["graph"],r["index"]) for r in saved["panels"]]
    require(len(keys) == len(set(keys)) == 48 and set(keys) == set(expected_records), "saved search did not cover exactly frozen primary cells")
    require({(r["graph"],r["index"]) for r in manifest["planned_panels"]} == set(keys), "manifest plan differs")
    footprint_map, input_hashes = {}, {"frozen_results": digest(frozen_path), "search_results": digest(result_path),
                                      "search_protocol": digest(protocol_path)}
    for graph, source in frozen["sources"].items():
        path = admission / "inputs" / graph
        input_hashes[graph] = digest(path)
        require(input_hashes[graph] == source["sha256"], "original matrix hash differs")
        neighbors, footprints, _ = load_graph(path)
        order = deterministic_rcm(neighbors)
        indices = [1+(2*j+1)*(len(order)//10-1)//24 for j in range(12)]
        require({index for name,index in expected_records if name == graph} == set(indices), "frozen primary selection differs from formula")
        for index in indices:
            require(expected_records[graph,index]["panel"] == order[10*index:10*(index+1)], "original IDs differ from independent RCM")
        footprint_map[graph] = footprints
        require(any(Path(name.replace('\\','/')).name == graph and value == input_hashes[graph]
                    for name,value in manifest["inputs"].items()), "search manifest does not match original input digest")
    require(any(Path(name.replace('\\','/')).name == "results.json.gz" and value == input_hashes["frozen_results"]
                for name,value in manifest["inputs"].items()), "search manifest frozen-result digest differs")
    rows = [verify_panel(row, expected_records[row["graph"],row["index"]], footprint_map[row["graph"]]) for row in saved["panels"]]
    summary = {"panels": len(rows), "masks_checked": 1024*len(rows),
               "clique_trades_verified": sum(r["verified_clique_trades"] for r in rows),
               "lower_improved": sum(r["verified_lower"] > r["frozen_lower"] for r in rows),
               "upper_improved": sum(r["verified_upper"] < r["frozen_upper"] for r in rows),
               "exact_before": sum(r["frozen_lower"] == r["frozen_upper"] for r in rows),
               "exact_after": sum(r["dimension_exact_by_matching_certificates"] for r in rows),
               "initial_gap_sum": sum(r["initial_gap"] for r in rows), "final_gap_sum": sum(r["final_gap"] for r in rows),
               "initial_gap_median": statistics.median(r["initial_gap"] for r in rows),
               "final_gap_median": statistics.median(r["final_gap"] for r in rows),
               "initial_gap_max": max(r["initial_gap"] for r in rows), "final_gap_max": max(r["final_gap"] for r in rows),
               "searcher_reported_complete_cliques": sum(r["searcher_reported_clique_status"] == "complete" for r in rows)}
    for field in ("panels", "lower_improved", "upper_improved", "exact_before", "exact_after"):
        require(receipt[field] == summary[field], f"server summary differs: {field}")
    graph_summary = []
    for graph in frozen["sources"]:
        subset = [r for r in rows if r["graph"] == graph]
        graph_summary.append({"graph": graph, "panels": len(subset),
                              "lower_improved": sum(r["verified_lower"] > r["frozen_lower"] for r in subset),
                              "upper_improved": sum(r["verified_upper"] < r["frozen_upper"] for r in subset),
                              "exact_before": sum(r["frozen_lower"] == r["frozen_upper"] for r in subset),
                              "exact_after": sum(r["verified_lower"] == r["verified_upper"] for r in subset),
                              "initial_gap_sum": sum(r["initial_gap"] for r in subset),
                              "final_gap_sum": sum(r["final_gap"] for r in subset),
                              "initial_gap_max": max(r["initial_gap"] for r in subset),
                              "final_gap_max": max(r["final_gap"] for r in subset)})
    report = {"status": "PASS", "completed_utc": datetime.now(timezone.utc).isoformat(),
              "python": platform.python_version(), "verifier_sha256": digest(__file__),
              "support_module_sha256": digest(Path(__file__).with_name("verify_large.py")),
              "input_sha256": input_hashes, "summary": summary, "per_graph": graph_summary,
              "independently_verified": ["Original panel IDs and selection formula", "All48 exact occupancy truth tables",
                                         "Full minimal-unsafe pair-trade incompatibility graphs via feasible-pair signatures",
                                         "Every saved clique trade and pairwise completeness", "Frozen and new integer conjunctions on all1024 requests per panel",
                                         f"Matching lower/upper certificates establish credit dimension on{summary['exact_after']} panels"],
              "not_independently_verified": ["Searcher's maximum-clique optimality and branch-and-bound termination history",
                                             "Completeness or optimality of LP restart search", "Timing or environment beyond recorded server metadata"],
              "interpretation": "A complete maximum clique search on the pair-trade graph does not prove the minimum counter dimension when the integer upper bound is larger."}
    return report, rows, graph_summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("search_dir", type=Path)
    parser.add_argument("output", type=Path, help="new output directory")
    parser.add_argument("--admission", type=Path, default=ADMISSION)
    args = parser.parse_args()
    require(not args.output.exists(), "output directory exists; choose a new one")
    report, rows, graph_summary = verify(args.search_dir, args.admission)
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / "verification.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    write_csv(args.output / "panels.csv", rows)
    write_csv(args.output / "per_graph.csv", graph_summary)
    print(json.dumps({"status": report["status"], **report["summary"]}))


if __name__ == "__main__":
    main()
