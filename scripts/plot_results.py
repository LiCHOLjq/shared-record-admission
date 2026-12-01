"""Render manuscript figures directly from the frozen shared-record admission results.

Usage: python scripts/plot_results.py
No experiments or fits are run. Raw inputs are never modified.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
from pathlib import Path
import platform

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures"
SOURCE = ROOT / "study" / "admission"
GRAPHS = [
    ("1138_bus.tar.gz", "1138-bus"),
    ("USAir97.tar.gz", "US Air"),
    ("bcsstk18.tar.gz", "BCS stiffness"),
    ("ca-GrQc.tar.gz", "Collaboration"),
]
BLUE = "#0072B2"
ORANGE = "#B55700"
GRAY = "#555F6B"
INK = "#20252B"
MM = 1 / 25.4
WIDTH = 158 * MM


def read_json(name):
    with gzip.open(SOURCE / name, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def csv_write(name, rows):
    with (OUT / name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def export(fig, name):
    fig.savefig(OUT / f"{name}.pdf", facecolor="white",
                metadata={"Title": name.replace("_", " "),
                          "Author": "", "Creator": "shared-record admission plot_results.py"})
    fig.savefig(OUT / f"{name}.png", dpi=400, facecolor="white")
    plt.close(fig)


def clean(ax, grid="y"):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis=grid, color="#E3E6E9", linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(length=2.5, width=0.6)


def primary_bounds(primary):
    fig, axs = plt.subplots(2, 2, figsize=(WIDTH, 120 * MM), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.095, right=0.98, top=0.85, bottom=0.105,
                        wspace=0.12, hspace=0.31)
    for k, ((source, name), ax) in enumerate(zip(GRAPHS, axs.flat)):
        records = primary[source]
        x = np.arange(1, 13)
        low = np.array([r["lower"] for r in records])
        high = np.array([r["upper"] for r in records])
        ax.vlines(x, low, high, color="#8B969F", lw=1.1, zorder=2)
        different = low != high
        ax.scatter(x[different], low[different], s=17, marker="o", color=BLUE, zorder=3)
        ax.scatter(x[different], high[different], s=17, marker="s", facecolor="white",
                   edgecolor=ORANGE, linewidth=0.85, zorder=3)
        ax.scatter(x[~different], low[~different], s=19, marker="D", color=INK, zorder=4)
        ax.set_title(f"({chr(97+k)}) {name}", loc="left", fontsize=9, fontweight="bold", pad=5)
        ax.set(xlim=(0.5, 12.5), ylim=(0, 18), xticks=x, yticks=[0, 4, 8, 12, 16])
        if k >= 2:
            ax.set_xlabel("Selected panel (1-12)")
        if k % 2 == 0:
            ax.set_ylabel("Credit-counter dimension")
        clean(ax)
    handles = [Line2D([], [], color=BLUE, marker="o", ls="", markersize=4,
                       label="Certified lower bound"),
               Line2D([], [], color=ORANGE, marker="s", markerfacecolor="white", ls="",
                       markersize=4, label="Constructive upper bound"),
               Line2D([], [], color=INK, marker="D", ls="", markersize=4,
                       label="Bounds coincide (exact)")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.52, 0.995),
               ncol=2, frameon=False, fontsize=7.7, columnspacing=1.3, handletextpad=0.5)
    export(fig, "primary_bounds")


def refusal_rates(summary):
    fig, ax = plt.subplots(figsize=(WIDTH, 119 * MM))
    fig.subplots_adjust(left=0.205, right=0.98, top=0.81, bottom=0.12)
    keys = [("trade", BLUE, "///", -0.24),
            ("additive", GRAY, None, 0),
            ("hunter", ORANGE, None, 0.24)]
    for i, row in enumerate(summary):
        for key, color, hatch, offset in keys:
            value = 100 * row[key] / row["feasible"]
            ax.barh(i + offset, value, height=0.19, color="white" if hatch else color,
                    edgecolor=color, hatch=hatch, linewidth=0.8, zorder=3)
            if not value:
                ax.plot(0, i + offset, "|", color=color, ms=7, clip_on=False)
            ax.text(value + 0.75, i + offset, f"{row[key]:,} ({value:.2f}%)",
                    va="center", ha="left", fontsize=7.4, color=INK)
    ax.set_yticks(range(len(summary)),
                  [f"{r['graph']}\n$n$ = {r['feasible']:,}" for r in summary])
    ax.set(xlim=(0, 60), ylim=(len(summary)-0.5, -0.5), xticks=[0, 10, 20, 30, 40, 50, 60],
           xlabel="Feasible requests refused (%)")
    ax.axhline(3.5, color="#BBC2C8", linewidth=0.8, zorder=1)
    clean(ax, "x")
    ax.tick_params(axis="y", length=0, pad=6)
    handles = [Patch(facecolor="white", edgecolor=BLUE, hatch="///",
                     label="Any single counter: certified lower bound"),
               Patch(facecolor=GRAY, label="Additive gate: measured refusals"),
               Patch(facecolor=ORANGE, label="Hunter gate: measured refusals")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.19, 0.995),
               ncol=1, frameon=False, fontsize=8, handlelength=1.5)
    export(fig, "refusal_rates")


def sensitivity(rows):
    configs = [("native", False), ("native", True), ("rcm", False), ("rcm", True)]
    fig, axs = plt.subplots(1, 2, figsize=(WIDTH, 76 * MM))
    fig.subplots_adjust(left=0.21, right=0.96, top=0.86, bottom=0.35, wspace=0.16)
    for k, ax in enumerate(axs):
        key = "at_least_two" if k == 0 else "at_least_three"
        data = np.array([[next(r[key] for r in rows if r["order"] == order
                          and r["warm"] == warm and r["quarter"] == quarter)
                          for quarter in (1, 2, 3)] for order, warm in configs])
        im = ax.imshow(data, cmap="Blues", vmin=0, vmax=48, aspect="auto", interpolation="nearest")
        for i in range(4):
            for j in range(3):
                value = data[i, j]
                ax.text(j, i, f"{value}/48", ha="center", va="center", fontsize=9,
                        color="white" if value >= 30 else INK,
                        fontweight="bold" if (i, j) == (2, 1) else "normal")
        ax.add_patch(Rectangle((0.5, 1.5), 1, 1, fill=False, edgecolor="#D55E00", lw=1.7))
        ax.set_xticks([0, 1, 2], ["1/4", "1/2", "3/4"])
        ax.set_xlabel(r"Capacity fraction $\alpha$")
        ax.set_yticks(range(4), ["Native / cold", "Native / warm", "RCM / cold", "RCM / warm"] if k==0 else [])
        ax.set_title(f"({chr(97+k)}) " + (r"$d_{\mathrm{credit}}\geq 2$" if k==0 else r"$d_{\mathrm{credit}}\geq 3$"),
                     loc="left", fontsize=10, fontweight="bold")
        ax.tick_params(length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
    cbax = fig.add_axes([0.29, 0.14, 0.59, 0.035])
    cb = fig.colorbar(im, cax=cbax, orientation="horizontal", ticks=[0, 12, 24, 36, 48])
    cb.set_label("Panels with the stated certified lower bound", fontsize=8, labelpad=3)
    cb.ax.tick_params(length=2, labelsize=7.5)
    export(fig, "sensitivity")


def large_bounds(large):
    fig, axs = plt.subplots(2, 2, figsize=(WIDTH, 103 * MM), sharey=True)
    fig.subplots_adjust(left=0.095, right=0.98, top=0.89, bottom=0.12,
                        wspace=0.12, hspace=0.38)
    for k, ((source, name), ax) in enumerate(zip(GRAPHS, axs.flat)):
        rs = large["sources"][source]
        x = np.arange(1, len(rs) + 1)
        lower = [max(r["lowers"]) for r in rs]
        ax.vlines(x, 0, lower, color="#AABAC7", lw=1.4, zorder=2)
        ax.scatter(x, lower, color=BLUE, marker="o", s=20, zorder=3)
        for xx, yy in zip(x, lower):
            ax.text(xx, yy+0.28, str(yy), ha="center", va="bottom", fontsize=7.7)
        ax.axhline(2, color=ORANGE, ls=(0, (3, 2)), lw=0.7, zorder=1)
        ax.set_title(f"({chr(97+k)}) {name} ($n$ = {len(rs)})", loc="left", fontsize=9, fontweight="bold", pad=5)
        ax.set(xlim=(0.5, 12.5), ylim=(0, 10), xticks=x, yticks=[0, 2, 4, 6, 8, 10])
        if k>=2:
            ax.set_xlabel("Selected panel")
        if k%2==0:
            ax.set_ylabel("Certified lower bound")
        clean(ax)
        if len(rs) < 12:
            ax.text(8.9, 5.0, "All 5 available\n64-row panels", ha="center", va="center",
                    fontsize=8, color=GRAY)
    export(fig, "large_bounds")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
                         "axes.labelsize": 8.5, "xtick.labelsize": 7.5,
                         "ytick.labelsize": 7.5, "axes.linewidth": 0.65,
                         "pdf.fonttype": 42, "ps.fonttype": 42,
                         "savefig.transparent": False})
    source = read_json("results.json.gz")
    large = read_json("large.json.gz")
    primary = {name: sorted([r for r in source["sources"][name]["rows"]
                            if r["order"] == "rcm" and not r["warm"] and r["quarter"] == 2],
                           key=lambda r: r["index"]) for name, _ in GRAPHS}
    assert all(len(rs) == 12 for rs in primary.values())
    summary = []
    points = []
    for filename, name in GRAPHS:
        rs = primary[filename]
        summary.append({"graph": name, "panels": len(rs), "feasible": sum(r["safe"] for r in rs),
                        "trade": sum(len(r["disjoint_safe_trades"]) for r in rs),
                        "additive": sum(r["additive_false_reject"] for r in rs),
                        "hunter": sum(r["tree_false_reject"] for r in rs)})
        for rank, r in enumerate(rs, 1):
            points.append({"graph": name, "source_archive": filename, "selected_panel": rank,
                           "archive_panel_index_zero_based": r["index"], "capacity_records": r["capacity"],
                           "lower_bound": r["lower"], "upper_bound": r["upper"],
                           "bounds_coincide": r["lower"] == r["upper"],
                           "hunter_decision_exact": r["tree_false_reject"] == 0})
    summary.append({"graph": "Pooled", **{key: sum(r[key] for r in summary)
                    for key in ("panels", "feasible", "trade", "additive", "hunter")}})
    assert [summary[-1][key] for key in ("feasible", "trade", "additive", "hunter")] == [13020,753,4608,122]
    assert sum(r["lower_bound"]>=2 for r in points)==42
    assert sum(r["lower_bound"]>=3 for r in points)==33
    assert sum(r["bounds_coincide"] for r in points)==16
    assert sum(r["hunter_decision_exact"] for r in points)==34
    csv_write("primary_bounds.csv", points)
    csv_write("refusal_rates.csv", [{**r, **{key+"_percent": 100*r[key]/r["feasible"]
              for key in ("trade", "additive", "hunter")}} for r in summary])
    regimes = []
    for order in ("native", "rcm"):
        for warm in (False, True):
            for quarter in (1, 2, 3):
                rs = [r for ss in source["sources"].values() for r in ss["rows"]
                      if r["order"]==order and r["warm"]==warm and r["quarter"]==quarter]
                assert len(rs)==48
                regimes.append({"order": order, "warm": warm, "quarter": quarter,
                                "alpha": quarter/4, "panels": len(rs),
                                "at_least_two": sum(r["lower"]>=2 for r in rs),
                                "at_least_three": sum(r["lower"]>=3 for r in rs)})
    assert sum(len(ss["rows"]) for ss in source["sources"].values())==576
    csv_write("sensitivity.csv", regimes)
    large_points=[]
    for filename, name in GRAPHS:
        for rank, r in enumerate(large["sources"][filename], 1):
            large_points.append({"graph": name, "source_archive": filename, "selected_panel": rank,
                                 "archive_panel_index_zero_based": r["index"],
                                 "capacity_records": r["capacity"],
                                 "certified_lower_bound": max(r["lowers"]),
                                 **{f"block_{i+1}_lower_bound": v for i,v in enumerate(r["lowers"])}})
    assert len(large_points)==41
    assert sum(r["certified_lower_bound"]>=2 for r in large_points)==39
    assert sum(r["certified_lower_bound"]>=3 for r in large_points)==38
    csv_write("large_bounds.csv", large_points)
    primary_bounds(primary)
    refusal_rates(summary)
    sensitivity(regimes)
    large_bounds(large)
    manifest = {
        "purpose": "Presentation of frozen experiment results; no experiments, fits or raw-data edits",
        "inputs": {str((SOURCE/name).relative_to(ROOT)): hashlib.sha256((SOURCE/name).read_bytes()).hexdigest()
                   for name in ("results.json.gz", "large.json.gz", "protocol.md", "large_protocol.md")},
        "script": str(Path(__file__).relative_to(ROOT)),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "software": {"python": platform.python_version(), "matplotlib": matplotlib.__version__, "numpy": np.__version__},
        "primary_selection": "order=rcm, warm=false, quarter=2; all 12 selected panels from each of four graphs",
        "panel_order": "Increasing zero-based archived panel index within each graph; figure labels are 1-based selected-panel ordinals",
        "dimension_intervals": "lower and upper are certified/constructive integer bounds, NOT statistical confidence intervals",
        "refusal_estimator": "Sum recorded refused masks over selected panels divided by sum recorded feasible masks; pooled results are ratio of totals",
        "trade_semantics": "len(disjoint_safe_trades) gives certified minimum refusals for ANY overflow-free single counter; not a measured fitted gate",
        "hunter_semantics": "tree_false_reject counts measured decision errors among feasible masks; zero does not imply exact load reconstruction",
        "sensitivity": "For each of 12 order/cache/quarter settings count lower>=2 and lower>=3 over 48 panels; no exclusions; same color range 0..48",
        "large_bounds": "Maximum of six recorded restricted-cube lower bounds per panel; not an exact dimension or an upper bound",
        "missing_and_exclusions": "None. US Air has only five full 64-row panels; no padding or fabricated points",
        "uncertainty": "None; exhaustive finite-mask decisions and deterministic certificates, not sampled demand frequencies",
        "smoothing": "None",
        "exports": {"width_mm": 158, "png_dpi": 400, "pdf": "vector; embedded TrueType fonts", "background": "opaque white"},
        "journal": "Generic manuscript figures; exact journal and submission phase unspecified",
        "procedural_reference": {"title": "Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents",
                                 "authors": "Timothy Kassis; Vinayak Agarwal; Yuhuan He; Darshil Patel; Aubrey M. Brueckner",
                                 "year": 2026, "url": "https://arxiv.org/abs/2609.00065",
                                 "doi": "10.48550/arXiv.2609.00065", "primary_record_checked": "2026-11-28",
                                 "scope": "Figure-production procedures only, not evidence for research claims"},
        "outputs": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(OUT.glob("*"))
                    if p.suffix in (".pdf", ".png", ".csv") and p.stem in
                    ("primary_bounds", "refusal_rates", "sensitivity", "large_bounds")},
    }
    (OUT / "results_provenance.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"primary":summary,"sensitivity":regimes,"outputs":list(manifest["outputs"])},indent=2))


if __name__ == "__main__":
    main()
