"""Independently verify frozen 64-row witnesses using only the Python standard library.

No imports from the frozen generator, optimizer, study utility, or audit code.
This checks retained strongest certificates, not completeness of witness search.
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
import tarfile
from collections import deque
from datetime import datetime, timezone
from pathlib import Path

ADMISSION = Path(__file__).resolve().parents[1] / "study" / "admission"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_graph(path):
    """Read named square main matrix; form symmetric, off-diagonal nonzero support."""
    path = Path(path)
    name = path.name.removesuffix(".tar.gz")
    with tarfile.open(path, "r:gz") as archive:
        stream = archive.extractfile(f"{name}/{name}.mtx")
        require(stream is not None, f"missing main matrix: {path}")
        with stream:
            banner = stream.readline().decode("ascii").strip().split()
            require(len(banner) == 5 and banner[0].lower() == "%%matrixmarket"
                    and banner[1:3] == ["matrix", "coordinate"], "unsupported Matrix Market banner")
            field = banner[3].lower()
            require(field in {"real", "integer", "pattern", "complex"}, "unsupported numeric field")
            content = (line.split() for line in stream if line.strip() and not line.lstrip().startswith(b"%"))
            n, m, stored = map(int, next(content))
            require(n == m and n > 0, "main matrix is not square")
            neighbors = [set() for _ in range(n)]
            actual = nonzero = diagonal = 0
            for values in content:
                actual += 1
                i, j = int(values[0]) - 1, int(values[1]) - 1
                require(0 <= i < n and 0 <= j < n, "coordinate outside matrix")
                present = field == "pattern" or any(float(x) != 0 for x in values[2:])
                if not present:
                    continue
                nonzero += 1
                if i == j:
                    diagonal += 1
                else:
                    neighbors[i].add(j)
                    neighbors[j].add(i)
            require(actual == stored, f"entry count mismatch: {path.name}")
    footprints = [row | {i} for i, row in enumerate(neighbors)]
    return neighbors, footprints, {"matrix_stored_entries": stored,
                                  "matrix_nonzero_stored_entries": nonzero,
                                  "matrix_nonzero_diagonal_entries": diagonal,
                                  "matrix_market_field": field, "matrix_market_symmetry": banner[4]}


def deterministic_rcm(neighbors):
    """Independent BFS implementation of the documented degree/index tie-break rule.

    Seed components in ascending (degree, original zero-based index), enqueue
    unseen neighbors in that same ordering, and reverse the full traversal.
    This reproduces the specified rule; it is not a claim about every RCM variant.
    """
    rank = lambda node: (len(neighbors[node]), node)
    visited = [False] * len(neighbors)
    traversal = []
    for seed in sorted(range(len(neighbors)), key=rank):
        if visited[seed]:
            continue
        visited[seed] = True
        pending = deque([seed])
        while pending:
            current = pending.popleft()
            traversal.append(current)
            fresh = sorted((v for v in neighbors[current] if not visited[v]), key=rank)
            for v in fresh:
                visited[v] = True
                pending.append(v)
    require(len(traversal) == len(neighbors), "incomplete RCM traversal")
    return list(reversed(traversal))


def record_union(footprints, positions):
    records = set()
    for position in positions:
        records.update(footprints[position])
    return records


def choose_background(owned, ids, block, capacity):
    free = set(block)
    outside = sorted((i for i in range(64) if i not in free),
                     key=lambda i: hashlib.sha256(str(ids[i]).encode("ascii")).digest())
    all_free = record_union(owned, block)
    covered = set()
    candidates = []
    for prefix_length in range(len(outside) + 1):
        low, high = len(covered), len(covered | all_free)
        candidates.append((abs(low + high - 2 * capacity), prefix_length, low, high))
        if prefix_length < len(outside):
            covered.update(owned[outside[prefix_length]])
    distance, prefix_length, low, high = min(candidates)
    return outside[:prefix_length], {"prefix_length": prefix_length,
                                    "attainable_min": low, "attainable_max": high,
                                    "twice_midpoint_distance": distance}


def verify(admission):
    admission = Path(admission)
    large_path = admission / "large.json.gz"
    primary_path = admission / "results.json.gz"
    frozen = json.loads(gzip.decompress(large_path.read_bytes()))
    primary = json.loads(gzip.decompress(primary_path.read_bytes()))
    require(frozen["protocol_sha256"] == digest(admission / "large_protocol.md"), "large protocol hash differs")
    expected_graphs = {"1138_bus.tar.gz", "USAir97.tar.gz", "bcsstk18.tar.gz", "ca-GrQc.tar.gz"}
    require(set(frozen["sources"]) == expected_graphs, "unexpected large-study graph set")
    graph_reports, panels, witnesses, restrictions = [], [], [], []
    input_hashes = {"large.json.gz": digest(large_path), "results.json.gz": digest(primary_path),
                    "large_protocol.md": digest(admission / "large_protocol.md")}
    for filename, rows in frozen["sources"].items():
        path = admission / "inputs" / filename
        input_hashes[f"inputs/{filename}"] = digest(path)
        require(input_hashes[f"inputs/{filename}"] == primary["sources"][filename]["sha256"],
                f"matrix hash differs: {filename}")
        neighbors, footprints, _ = load_graph(path)
        require(len(neighbors) == primary["sources"][filename]["n"], "n differs from primary record")
        order = deterministic_rcm(neighbors)
        total, selected = len(order) // 64, min(len(order) // 64, 12)
        expected_indices = [(2*j + 1)*total // (2*selected) for j in range(selected)]
        require([row["index"] for row in rows] == expected_indices, "64-row sampling formula mismatch")
        graph_panels = []
        for ordinal, row in enumerate(rows, 1):
            index, ids = row["index"], row["ids"]
            tag = f"{filename}:index={index}"
            require(ids == order[64*index:64*(index+1)], f"RCM panel IDs differ: {tag}")
            require(len(ids) == len(set(ids)) == 64, f"invalid panel IDs: {tag}")
            owned = [footprints[i] for i in ids]
            union_size = len(record_union(owned, range(64)))
            capacity = union_size // 2
            require(row["capacity"] == capacity, f"capacity differs: {tag}")
            lowers = row["lowers"]
            require(len(lowers) == 6 and all(type(x) is int and x >= 1 for x in lowers), "invalid local lower bounds")
            require(len(row["fixed_prefixes"]) == 6, "invalid prefix count")
            backgrounds = []
            for block_index in range(6):
                block = list(range(10*block_index, 10*block_index+10))
                fixed, prefix_info = choose_background(owned, ids, block, capacity)
                require(len(fixed) == row["fixed_prefixes"][block_index], f"prefix differs: {tag}:{block_index}")
                backgrounds.append(fixed)
                restrictions.append({"graph": filename, "panel_index": index,
                                     "block_index_zero_based": block_index, "recorded_lower": lowers[block_index],
                                     "background_mask_decimal": str(sum(1 << i for i in fixed)), **prefix_info})
            strongest = row["strongest"]
            best_index = lowers.index(max(lowers))
            block = list(range(10*best_index, 10*best_index+10))
            fixed = backgrounds[best_index]
            require(strongest["block"] == block and strongest["fixed"] == fixed, f"strongest selection differs: {tag}")
            lower = strongest["lower"]
            require(lower == max(lowers), f"strongest lower differs: {tag}")
            free_mask, fixed_mask = sum(1 << i for i in block), sum(1 << i for i in fixed)
            pairs, unsafe_vertices, occupancy_cache = set(), set(), {}
            for number, trade in enumerate(strongest["trades"], 1):
                require(len(trade) == 4, "invalid trade length")
                masks = [int(value) for value in trade]
                require(all(0 <= value < (1 << 64) for value in masks), "mask outside unsigned 64-bit range")
                for mask in masks:
                    require(mask & fixed_mask == fixed_mask and mask & ~(fixed_mask | free_mask) == 0,
                            f"trade outside selected restriction: {tag}")
                    if mask not in occupancy_cache:
                        occupancy_cache[mask] = len(record_union(owned, (i for i in range(64) if mask >> i & 1)))
                u, v, p, q = masks
                costs = [occupancy_cache[mask] for mask in masks]
                require(costs[0] > capacity and costs[1] > capacity and costs[2] <= capacity and costs[3] <= capacity,
                        f"unsafe/feasible labels fail: {tag}:{number}")
                require(all(((u >> i) & 1) + ((v >> i) & 1) == ((p >> i) & 1) + ((q >> i) & 1)
                            for i in range(64)), f"row incidence equality fails: {tag}:{number}")
                require(u != v and p != q, f"repeated member within trade: {tag}")
                pair = tuple(sorted((u, v)))
                require(pair not in pairs, f"duplicate unsafe pair: {tag}")
                pairs.add(pair)
                unsafe_vertices.update(pair)
                witnesses.append({"graph": filename, "panel_index": index, "trade_number": number,
                                  "capacity": capacity, **{name: str(mask) for name, mask in zip(("U", "V", "P", "Q"), masks)},
                                  **{f"occupancy_{name}": value for name, value in zip(("U", "V", "P", "Q"), costs)}})
            if lower >= 2:
                require(len(unsafe_vertices) == lower, f"clique cardinality differs: {tag}")
                require(pairs == set(itertools.combinations(sorted(unsafe_vertices), 2)),
                        f"incomplete unsafe clique witnesses: {tag}")
            else:
                require(not pairs, f"unexpected trade for trivial bound: {tag}")
            detail = {"graph": filename, "selection_ordinal": ordinal, "panel_index": index,
                      "union_size": union_size, "capacity": capacity, "verified_lower": lower,
                      "strongest_block_zero_based": best_index, "fixed_rows": len(fixed),
                      "verified_trades": len(pairs), "distinct_witness_masks_evaluated": len(occupancy_cache)}
            panels.append(detail)
            graph_panels.append(detail)
        graph_reports.append({"graph": filename, "n": len(order), "eligible_full_panels": total,
                              "selected_indices": expected_indices, "panels": len(graph_panels),
                              "exclude_one": sum(p["verified_lower"] >= 2 for p in graph_panels),
                              "exclude_two": sum(p["verified_lower"] >= 3 for p in graph_panels),
                              "max_lower": max(p["verified_lower"] for p in graph_panels)})
    counts = {"panels": len(panels), "exclude_one": sum(p["verified_lower"] >= 2 for p in panels),
              "exclude_two": sum(p["verified_lower"] >= 3 for p in panels),
              "verified_trades": len(witnesses), "reconstructed_backgrounds": len(restrictions),
              "distinct_panel_witness_masks_evaluated": sum(p["distinct_witness_masks_evaluated"] for p in panels)}
    require((counts["panels"], counts["exclude_one"], counts["exclude_two"]) == (41, 39, 38), "headline conclusion mismatch")
    report = {"status": "PASS", "completed_utc": datetime.now(timezone.utc).isoformat(),
              "python": platform.python_version(), "verifier_sha256": digest(__file__),
              "input_sha256": input_hashes, "counts": counts, "graphs": graph_reports,
              "scope": "Independent standard-library reconstruction of original matrices, deterministic RCM, selection, all background prefixes, and every retained strongest 64-row trade; complete pairwise clique certificate checked.",
              "limits": ["Does not rerun the heuristic witness search or establish its completeness.",
                         "Other local lower bounds are recorded but their unretained witnesses are not independently certified.",
                         "A verified lower bound of one does not establish single-counter feasibility.",
                         "No 64-variable truth table or global upper bound is constructed.",
                         "Matrix digests are cross-checked against the frozen primary record; this is consistency, not external authentication."]}
    return report, panels, witnesses, restrictions


def write_csv(path, rows):
    require(bool(rows), "cannot infer CSV schema from empty rows")
    with Path(path).open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new output directory")
    parser.add_argument("--admission", type=Path, default=ADMISSION)
    args = parser.parse_args()
    require(not args.output.exists(), "output directory already exists; use a new directory")
    report, panels, witnesses, restrictions = verify(args.admission)
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / "verification.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    write_csv(args.output / "panels.csv", panels)
    write_csv(args.output / "witnesses.csv", witnesses)
    write_csv(args.output / "restrictions.csv", restrictions)
    print(json.dumps({"status": report["status"], **report["counts"]}))


if __name__ == "__main__":
    main()
