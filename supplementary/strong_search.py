"""Calibrate frozen shared-record admission bounds with exact clique search and deterministic LP restarts.

Run --self-test locally. Run the full prescribed 48-cell calibration with
--artifact-dir study --output /new/output/directory.
No raw inputs are modified and no network access is used.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import itertools
import json
from math import gcd
import os
from pathlib import Path
import platform
import sys
import tarfile
import time

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
              "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

HERE = Path(__file__).resolve().parent
PROTOCOL_HASH = "9031af1dde7567119b551064aab1f7f5a836fecdfeb161e3fa7faaadffe1319e"
GRAPHS = ("1138_bus.tar.gz", "USAir97.tar.gz", "bcsstk18.tar.gz", "ca-GrQc.tar.gz")
CLIQUE_SECONDS = 30.0
UPPER_SECONDS = 30.0
LP_SECONDS = 5.0
ORDERS = ("degree_desc", "degree_asc", "mask_asc", "mask_desc", "size_desc", "size_asc")
GROUPINGS = ("first_fit", "largest_compatible")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def utc():
    return datetime.now(timezone.utc).isoformat()


def bit_vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def load_footprints(path):
    name = path.name.split(".")[0]
    with tarfile.open(path, "r:gz") as archive:
        stream = archive.extractfile(f"{name}/{name}.mtx")
        require(stream is not None, "Missing main matrix")
        lines = (line.split() for line in stream if line.strip() and not line.startswith(b"%"))
        n, m, nnz = map(int, next(lines))
        require(n == m, "Expected square main matrix")
        adj = [{i} for i in range(n)]
        seen = 0
        for values in lines:
            seen += 1
            i, j = int(values[0])-1, int(values[1])-1
            require(0 <= i < n and 0 <= j < n, "Matrix index outside dimensions")
            if len(values) == 2 or float(values[2]) != 0:
                adj[i].add(j)
                adj[j].add(i)
        require(seen == nnz, "Matrix entry count mismatch")
    return adj


def exact_values(sets):
    unions = [set()]
    for footprint in sets:
        unions.extend([old | footprint for old in unions])
    return [len(value) for value in unions]


def boundaries(safe, n):
    unsafe = [m for m, ok in enumerate(safe) if not ok and
              all(safe[m ^ (1 << i)] for i in range(n) if m & (1 << i))]
    maximal = [m for m, ok in enumerate(safe) if ok and
               all(not safe[m | (1 << i)] for i in range(n) if not m & (1 << i))]
    return unsafe, maximal


def split_safe(u, v, safe):
    common, both = u & v, u ^ v
    part = both
    while True:
        p, q = common | part, common | (both ^ part)
        if safe[p] and safe[q]:
            return p, q
        if not part:
            return None
        part = (part - 1) & both


def incompatibility_graph(unsafe, safe):
    adjacency = [0] * len(unsafe)
    proofs = {}
    for i, j in itertools.combinations(range(len(unsafe)), 2):
        pair = split_safe(unsafe[i], unsafe[j], safe)
        if pair is not None:
            adjacency[i] |= 1 << j
            adjacency[j] |= 1 << i
            proofs[i, j] = pair
    return adjacency, proofs


def verify_clique(clique, adjacency):
    require(len(clique) == len(set(clique)), "Duplicate clique vertex")
    require(all(0 <= i < len(adjacency) for i in clique), "Invalid clique vertex")
    require(all(adjacency[i] & (1 << j) for i, j in itertools.combinations(clique, 2)),
            "Clique contains a missing edge")


class Deadline(Exception):
    pass


def maximum_clique(adjacency, initial=(), seconds=CLIQUE_SECONDS):
    """Exact bitset/color BnB. A timeout returns certified incumbent/root bounds."""
    verify_clique(initial, adjacency)
    n = len(adjacency)
    full = (1 << n) - 1
    for i, neighbors in enumerate(adjacency):
        require(not neighbors & (1 << i) and not neighbors & ~full, "Invalid graph bitset")
        require(all(adjacency[j] & (1 << i) for j in bit_vertices(neighbors)), "Asymmetric graph")
    best = list(initial)
    nodes = prunes = 0
    started = time.perf_counter()
    deadline = started + seconds

    def check():
        if time.perf_counter() >= deadline:
            raise Deadline

    def color_sort(candidates, timed=True):
        # Each batch is an independent set: its color is a valid clique upper bound.
        order, colors = [], []
        remaining, color = candidates, 0
        while remaining:
            if timed:
                check()
            color += 1
            available = remaining
            while available:
                bit = available & -available
                v = bit.bit_length() - 1
                remaining ^= bit
                available &= ~bit
                available &= ~adjacency[v]
                order.append(v)
                colors.append(color)
        return order, colors

    _, initial_colors = color_sort(full, timed=False)
    root_upper = initial_colors[-1] if initial_colors else 0
    require(len(best) <= root_upper, "Invalid root clique bound")

    def expand(current, candidates):
        nonlocal best, nodes, prunes
        check()
        nodes += 1
        if not candidates:
            if len(current) > len(best):
                best = current[:]
            return
        ordered, colors = color_sort(candidates)
        for position in range(len(ordered)-1, -1, -1):
            check()
            if len(current) + colors[position] <= len(best):
                prunes += 1
                return
            v = ordered[position]
            child = candidates & adjacency[v]
            if child:
                expand(current + [v], child)
            elif len(current) + 1 > len(best):
                best = current + [v]
            candidates &= ~(1 << v)

    timed_out = False
    try:
        expand([], full)
    except Deadline:
        timed_out = True
    verify_clique(best, adjacency)
    return {"status": "timeout" if timed_out else "complete", "clique_vertices": sorted(best),
            "graph_clique_lower": len(best), "graph_clique_upper": root_upper if timed_out else len(best),
            "root_coloring_upper": root_upper, "visited_nodes": nodes, "color_bound_prunes": prunes,
            "elapsed_seconds": time.perf_counter()-started, "budget_seconds": seconds,
            "maximum_proved": not timed_out}


def scores(weights):
    values = [0]
    for w in weights:
        values.extend([v+w for v in values])
    return values


def verify_rules(rules, safe, n):
    require(bool(rules), "Counter convention requires at least one rule")
    accepted = [True] * len(safe)
    for rule in rules:
        require(len(rule) == n+1 and all(type(v) is int and v >= 0 for v in rule), "Invalid integer rule")
        accepted = [ok and val <= rule[-1] for ok, val in zip(accepted, scores(rule[:-1]))]
    require(accepted == safe, "Integer conjunction disagrees with exact occupancy")


def canonical_rules(rules):
    return [list(row) for row in sorted(set(tuple(row) for row in rules))]


def rule_key(rules):
    return (len(rules), sum(max(1, v.bit_length()) for row in rules for v in row), tuple(map(tuple, rules)))


def vertex_order(name, unsafe, adjacency):
    degree = [a.bit_count() for a in adjacency]
    key = {
        "degree_desc": lambda i: (-degree[i], unsafe[i]),
        "degree_asc": lambda i: (degree[i], unsafe[i]),
        "mask_asc": lambda i: unsafe[i],
        "mask_desc": lambda i: -unsafe[i],
        "size_desc": lambda i: (-unsafe[i].bit_count(), -degree[i], unsafe[i]),
        "size_asc": lambda i: (unsafe[i].bit_count(), -degree[i], unsafe[i]),
    }[name]
    return sorted(range(len(unsafe)), key=key)


def make_groups(order, adjacency, policy):
    groups, masks = [], []
    for vertex in order:
        compatible = [i for i, mask in enumerate(masks) if not adjacency[vertex] & mask]
        if compatible:
            index = compatible[0] if policy == "first_fit" else min(compatible, key=lambda i: (-len(groups[i]), i))
            groups[index].append(vertex)
            masks[index] |= 1 << vertex
        else:
            groups.append([vertex])
            masks.append(1 << vertex)
    return groups


def stronger_upper(unsafe, maximal, adjacency, safe, n, initial, lower, linprog, seconds=UPPER_SECONDS):
    started = time.perf_counter()
    deadline = started + seconds
    best = canonical_rules(initial)
    verify_rules(best, safe, n)
    trials, lp_calls = [], []
    status = "complete"

    def remaining():
        value = deadline-time.perf_counter()
        if value <= 0:
            raise Deadline
        return value

    def fit(group):
        limit = min(LP_SECONDS, remaining())
        X = [[int(bool(m & (1 << i))) for i in range(n)]+[-1] for m in maximal]
        X += [[-int(bool(m & (1 << i))) for i in range(n)]+[1] for m in group]
        call_start = time.perf_counter()
        result = linprog([1]*n+[0], A_ub=X, b_ub=[0]*len(maximal)+[-1]*len(group),
                         bounds=[(0, None)]*(n+1), method="highs", options={"time_limit": limit})
        info = {"group_size": len(group), "status": int(result.status), "success": bool(result.success),
                "elapsed_seconds": time.perf_counter()-call_start, "time_limit_seconds": limit,
                "integer_verified": False}
        lp_calls.append(info)
        remaining()  # discard any candidate returning after the stage deadline
        if not result.success:
            return None
        weights = [int(round(float(x)*10000)) for x in result.x[:-1]]
        if min(weights, default=0) < 0:
            return None
        values = scores(weights)
        threshold = max(values[m] for m in maximal)
        if any(values[m] <= threshold for m in group):
            return None
        divisor = gcd(*weights, threshold) or 1
        rule = [v//divisor for v in weights]+[threshold//divisor]
        info["integer_verified"] = True
        return rule

    def construct(group):
        remaining()
        rule = fit(group)
        if rule is not None:
            return [rule]
        if len(group) == 1:
            m = group[0]
            return [[int(bool(m & (1 << i))) for i in range(n)]+[m.bit_count()-1]]
        half = len(group)//2
        return construct(group[:half]) + construct(group[half:])

    if len(best) == lower:
        status = "bounds_met"
    else:
        try:
            for name in ORDERS:
                for grouping in GROUPINGS:
                    remaining()
                    begin = time.perf_counter()
                    trial = {"order": name, "grouping": grouping, "status": "incomplete"}
                    trials.append(trial)
                    groups = make_groups(vertex_order(name, unsafe, adjacency), adjacency, grouping)
                    candidate = []
                    for group in groups:
                        candidate.extend(construct(sorted(unsafe[i] for i in group)))
                    candidate = canonical_rules(candidate or [[0]*(n+1)])
                    verify_rules(candidate, safe, n)
                    trial.update(status="verified", groups=len(groups), upper=len(candidate),
                                 elapsed_seconds=time.perf_counter()-begin, all_masks_verified=len(safe))
                    if rule_key(candidate) < rule_key(best):
                        best = candidate
                        trial["incumbent_improved"] = True
                    if len(best) == lower:
                        status = "bounds_met"
                        break
                if status == "bounds_met":
                    break
        except Deadline:
            status = "timeout"
            if trials and trials[-1]["status"] == "incomplete":
                trials[-1].update(status="discarded_on_timeout", elapsed_seconds=time.perf_counter()-begin)
    verify_rules(best, safe, n)
    return {"status": status, "rules": best, "upper": len(best), "trials": trials,
            "lp_calls": lp_calls, "elapsed_seconds": time.perf_counter()-started,
            "budget_seconds": seconds, "all_masks_verified": len(safe),
            "max_weight": max(v for row in best for v in row[:-1]),
            "max_budget": max(row[-1] for row in best),
            "total_unsigned_parameter_bits": rule_key(best)[1]}


def evaluate_cell(graph_name, record, footprints, linprog):
    n = len(record["panel"])
    require(n == 10, "Expected ten-row primary cell")
    started = time.perf_counter()
    needed = [footprints[i] for i in record["panel"]]
    exact = exact_values(needed)
    require(record["capacity"] == exact[-1]//2, "Capacity mismatch")
    safe = [v <= record["capacity"] for v in exact]
    require(sum(safe) == record["safe"], "Feasible count mismatch")
    verify_rules(record["rules"], safe, n)
    unsafe, maximal = boundaries(safe, n)
    adjacency, proofs = incompatibility_graph(unsafe, safe)
    indices = {mask: i for i, mask in enumerate(unsafe)}
    frozen_clique = [indices[mask] for mask in record["clique"]]
    verify_clique(frozen_clique, adjacency)
    require(record["lower"] == max(1, len(frozen_clique)), "Frozen lower mismatch")
    require(record["upper"] == len(record["rules"]), "Frozen upper mismatch")
    graph_seconds = time.perf_counter()-started
    lower_search = maximum_clique(adjacency, frozen_clique)
    clique = lower_search["clique_vertices"]
    dimension_lower = max(1, len(clique))
    upper_search = stronger_upper(unsafe, maximal, adjacency, safe, n, record["rules"],
                                  dimension_lower, linprog)
    require(record["lower"] <= dimension_lower <= upper_search["upper"] <= record["upper"], "Invalid final bound ordering")
    trades = []
    for i, j in itertools.combinations(clique, 2):
        p, q = proofs[min(i,j), max(i,j)]
        u, v = unsafe[i], unsafe[j]
        require(not safe[u] and not safe[v] and safe[p] and safe[q], "Invalid final trade labels")
        require((u&v, u|v) == (p&q, p|q), "Invalid final trade incidence")
        trades.append([u, v, p, q])
    graph_payload = {"vertices": unsafe, "adjacency_decimal": [str(x) for x in adjacency]}
    return {"graph": graph_name, "index": record["index"], "panel": record["panel"],
            "capacity": record["capacity"], "safe_masks": sum(safe),
            "frozen_lower": record["lower"], "frozen_upper": record["upper"],
            "dimension_lower": dimension_lower, "dimension_upper": upper_search["upper"],
            "dimension_exact": dimension_lower == upper_search["upper"],
            "initial_gap": record["upper"]-record["lower"],
            "final_gap": upper_search["upper"]-dimension_lower,
            "graph_build_and_input_validation_seconds": graph_seconds,
            "minimal_unsafe_count": len(unsafe), "maximal_feasible_count": len(maximal),
            "graph_edges": sum(a.bit_count() for a in adjacency)//2,
            "incompatibility_graph": graph_payload,
            "graph_sha256": hashlib.sha256(json.dumps(graph_payload, sort_keys=True).encode()).hexdigest(),
            "lower_search": lower_search, "upper_search": upper_search,
            "clique_masks": [unsafe[i] for i in clique], "clique_trades": trades,
            "verification": {"frozen_rules_all_masks": True, "new_rules_all_masks": True,
                             "new_clique_and_trades": True, "masks": 1 << n},
            "total_seconds": time.perf_counter()-started}


def summary_row(result):
    keys = ("graph", "index", "frozen_lower", "frozen_upper", "dimension_lower", "dimension_upper",
            "dimension_exact", "initial_gap", "final_gap", "safe_masks", "minimal_unsafe_count",
            "graph_edges", "graph_build_and_input_validation_seconds", "total_seconds")
    row = {key: result[key] for key in keys}
    row.update(clique_status=result["lower_search"]["status"],
               graph_clique_lower=result["lower_search"]["graph_clique_lower"],
               graph_clique_upper=result["lower_search"]["graph_clique_upper"],
               clique_seconds=result["lower_search"]["elapsed_seconds"],
               clique_nodes=result["lower_search"]["visited_nodes"],
               upper_status=result["upper_search"]["status"],
               upper_seconds=result["upper_search"]["elapsed_seconds"],
               lp_calls=len(result["upper_search"]["lp_calls"]))
    return row


def run(artifact, output):
    import numpy
    import scipy
    from scipy.optimize import linprog
    artifact = artifact.resolve()
    output = output.resolve()
    require(artifact != output and artifact not in output.parents, "Output must be outside frozen artifact")
    protocol = HERE / "protocol_search.md"
    require(sha(protocol) == PROTOCOL_HASH, "Protocol differs from the pre-search version; explicitly version a protocol amendment")
    frozen_path = artifact / "admission" / "results.json.gz"
    frozen = json.loads(gzip.decompress(frozen_path.read_bytes()))
    require(set(frozen["sources"]) == set(GRAPHS), "Unexpected source graph set")
    plan = []
    inputs = {"study/admission/results.json.gz": sha(frozen_path), "supplementary/protocol_search.md": sha(protocol)}
    for graph in GRAPHS:
        cells = sorted([r for r in frozen["sources"][graph]["rows"] if r["order"] == "rcm"
                        and not r["warm"] and r["quarter"] == 2], key=lambda r:r["index"])
        require(len(cells) == 12 and len({r["index"] for r in cells}) == 12, "Expected twelve unique primary panels per graph")
        archive = artifact / "admission" / "inputs" / graph
        inputs["study/admission/inputs/" + graph] = sha(archive)
        require(inputs["study/admission/inputs/" + graph] == frozen["sources"][graph]["sha256"], "Matrix archive digest mismatch")
        plan.extend((graph, r) for r in cells)
    require(len(plan) == 48, "Expected 48 planned cells")
    output.mkdir(parents=True, exist_ok=False)
    manifest = {"status": "running", "started_utc": utc(), "protocol_sha256": PROTOCOL_HASH,
                "script_sha256": sha(__file__), "inputs": inputs,
                "planned_panels": [{"graph": g, "index": r["index"]} for g,r in plan],
                "budgets_seconds": {"clique_per_panel": CLIQUE_SECONDS, "upper_per_panel": UPPER_SECONDS,
                                     "lp_per_call_maximum": LP_SECONDS},
                "versions": {"python": platform.python_version(), "numpy": numpy.__version__, "scipy": scipy.__version__},
                "platform": platform.platform(), "processor": platform.processor(),
                "numerical_threads": {name: os.environ[name] for name in
                    ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS")},
                "interpretation": "Exact clique optimum is not necessarily credit-counter dimension; all final conjunctions verified on 1024 masks"}
    if hasattr(os, "sched_getaffinity"):
        manifest["cpu_affinity"] = sorted(os.sched_getaffinity(0))
    write_json(output/"manifest.json", manifest)
    results = []
    clock_start = time.perf_counter()
    try:
        current_graph, footprints = None, None
        with (output/"panels.jsonl").open("x", encoding="utf-8") as stream:
            for graph, record in plan:
                if graph != current_graph:
                    footprints = load_footprints(artifact/"admission"/"inputs"/graph)
                    current_graph = graph
                result = evaluate_cell(graph, record, footprints, linprog)
                results.append(result)
                stream.write(json.dumps(result, separators=(",", ":"))+"\n")
                stream.flush()
                os.fsync(stream.fileno())
                print(json.dumps(summary_row(result)), flush=True)
    except BaseException as error:
        manifest.update(status="interrupted", completed_panels=len(results), ended_utc=utc(),
                        elapsed_seconds=time.perf_counter()-clock_start, error_type=type(error).__name__, error=str(error))
        write_json(output/"manifest.json", manifest)
        raise
    require(len(results) == 48, "Incomplete calibration cannot be reported as complete")
    write_json(output/"results.json", {"protocol_sha256": PROTOCOL_HASH, "panels": results})
    rows = [summary_row(r) for r in results]
    with (output/"summary.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    receipt = {"status": "complete", "panels": len(results), "protocol_sha256": PROTOCOL_HASH,
               "elapsed_seconds": time.perf_counter()-clock_start,
               "clique_completed": sum(r["lower_search"]["status"] == "complete" for r in results),
               "clique_timeouts": sum(r["lower_search"]["status"] == "timeout" for r in results),
               "upper_timeouts": sum(r["upper_search"]["status"] == "timeout" for r in results),
               "lower_improved": sum(r["dimension_lower"] > r["frozen_lower"] for r in results),
               "upper_improved": sum(r["dimension_upper"] < r["frozen_upper"] for r in results),
               "exact_before": sum(r["frozen_lower"] == r["frozen_upper"] for r in results),
               "exact_after": sum(r["dimension_exact"] for r in results),
               "all_final_certificates_verified": True,
               "outputs": {name:sha(output/name) for name in ("results.json", "summary.csv", "panels.jsonl")}}
    write_json(output/"receipt.json", receipt)
    manifest.update(status="complete", ended_utc=utc(), completed_panels=48, elapsed_seconds=receipt["elapsed_seconds"])
    write_json(output/"manifest.json", manifest)
    print(json.dumps(receipt), flush=True)


def brute_clique(adjacency):
    best = 0
    for subset in range(1 << len(adjacency)):
        if subset.bit_count() <= best:
            continue
        vertices = list(bit_vertices(subset))
        if all(adjacency[i] & (1 << j) for i,j in itertools.combinations(vertices,2)):
            best = len(vertices)
    return best


def self_test():
    from scipy.optimize import linprog
    tested = 0
    for n in range(6):
        pairs = list(itertools.combinations(range(n), 2))
        for code in range(1 << len(pairs)):
            graph = [0]*n
            for k,(i,j) in enumerate(pairs):
                if code & (1 << k):
                    graph[i] |= 1 << j
                    graph[j] |= 1 << i
            result = maximum_clique(graph, seconds=5)
            require(result["maximum_proved"] and result["graph_clique_lower"] == brute_clique(graph), "Brute-force clique disagreement")
            tested += 1
    structured = []
    for n in (6,8,10):
        structured.append([((1 << n)-1) ^ (1 << i) for i in range(n)])
        structured.append([0]*n)
        structured.append([(1 << ((i-1)%n)) | (1 << ((i+1)%n)) for i in range(n)])
    for graph in structured:
        result = maximum_clique(graph, seconds=5)
        require(result["maximum_proved"] and result["graph_clique_lower"] == brute_clique(graph), "Structured clique disagreement")
    timeout = maximum_clique(structured[0], seconds=0)
    require(timeout["status"] == "timeout" and not timeout["maximum_proved"] and
            timeout["graph_clique_lower"] <= brute_clique(structured[0]) <= timeout["graph_clique_upper"], "Invalid timeout bounds")
    cases = [([{0},{1},{2}], 1, 1), ([{0,1},{0,1},{2,3},{2,3}], 2, 2),
             ([{0,1},{1,2},{2,3},{3,4},{0,4}], 3, None), ([set(),set()], 0, 1)]
    for sets,capacity,expected in cases:
        n=len(sets)
        safe=[v <= capacity for v in exact_values(sets)]
        unsafe,maximal=boundaries(safe,n)
        adjacency,proofs=incompatibility_graph(unsafe,safe)
        # Independently enumerate feasible-pair signatures to check every edge.
        feasible=[m for m,v in enumerate(safe) if v]
        signatures={(p&q,p|q) for p in feasible for q in feasible}
        for i,j in itertools.combinations(range(len(unsafe)),2):
            require(bool(adjacency[i] & (1 << j)) == ((unsafe[i]&unsafe[j],unsafe[i]|unsafe[j]) in signatures), "Trade graph disagreement")
        initial=[[int(bool(m & (1 << i))) for i in range(n)]+[m.bit_count()-1] for m in unsafe] or [[0]*(n+1)]
        verify_rules(initial,safe,n)
        clique=maximum_clique(adjacency,seconds=5)
        lower=max(1,clique["graph_clique_lower"])
        upper=stronger_upper(unsafe,maximal,adjacency,safe,n,initial,lower,linprog,seconds=5)
        verify_rules(upper["rules"],safe,n)
        if expected is not None:
            require(lower == upper["upper"] == expected, "Synthetic exact dimension disagreement")
        if len(initial) > lower:
            short=stronger_upper(unsafe,maximal,adjacency,safe,n,initial,lower,linprog,seconds=0)
            require(short["status"] == "timeout", "Upper timeout not reported")
            verify_rules(short["rules"],safe,n)
    print(json.dumps({"self_test":"passed", "all_undirected_graphs_up_to_five_vertices":tested,
                      "larger_structured_graphs":len(structured), "synthetic_footprint_cases":len(cases),
                      "timeout_bounds_checked":True, "experimental_panels_run":0}))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--artifact-dir", type=Path, default=HERE.parent/"study")
    parser.add_argument("--output", type=Path)
    args=parser.parse_args()
    if args.self_test:
        require(args.output is None, "Self-test has no experimental output directory")
        self_test()
    else:
        require(args.output is not None, "Provide a new --output directory")
        run(args.artifact_dir,args.output)


if __name__ == "__main__":
    main()
