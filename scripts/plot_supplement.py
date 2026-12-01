"""Plot and tabulate already-completed shared-record admission supplementary analyses.

No experiments, searches, or model fits are run. Run with standard Python plus
Matplotlib and NumPy: python scripts/plot_supplement.py
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
from pathlib import Path
import platform
import statistics

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REV = ROOT / "figures"
OUT = ROOT / "figures"
SEARCH = ROOT / "results" / "search"
DESC = ROOT / "results" / "description"
GRAPHS = [("1138_bus.tar.gz", "1138-bus"), ("USAir97.tar.gz", "US Air"),
          ("bcsstk18.tar.gz", "BCS stiffness"), ("ca-GrQc.tar.gz", "Collaboration")]
MM = 1/25.4
BLUE = "#0072B2"
DARKBLUE = "#005384"
GRAY = "#737D86"
INK = "#20252B"


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_csv(path, rows):
    with Path(path).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def export(fig, stem):
    fig.savefig(OUT/(stem+".pdf"), facecolor="white", metadata={"Title":stem.replace("_"," "),"Author":""})
    fig.savefig(OUT/(stem+".png"), dpi=400, facecolor="white")
    plt.close(fig)


def plot_search(rows):
    fig, axs = plt.subplots(2,2,figsize=(158*MM,120*MM),sharex=True,sharey=True)
    fig.subplots_adjust(left=.105,right=.98,top=.865,bottom=.11,wspace=.13,hspace=.32)
    for k, ((graph,name),ax) in enumerate(zip(GRAPHS,axs.flat)):
        subset = sorted([r for r in rows if r["graph"]==graph],key=lambda r:r["archive_index"])
        x=np.arange(1,13)
        low=np.array([r["lower"] for r in subset])
        old=np.array([r["original_upper"] for r in subset])
        new=np.array([r["enhanced_upper"] for r in subset])
        ax.vlines(x-.28,low,old,color=GRAY,lw=.8,zorder=2)
        ax.vlines(x+.28,low,new,color=BLUE,lw=.9,zorder=2)
        ax.hlines(low,x-.28,x+.28,color="#9AA3AC",lw=.6,zorder=2)
        ax.scatter(x-.28,old,marker="o",s=14,facecolors="white",edgecolors=GRAY,linewidths=.9,zorder=3)
        ax.scatter(x+.28,new,marker="s",s=14,color=BLUE,zorder=3)
        ax.scatter(x,low,marker="D",s=12,color=INK,zorder=4)
        ax.set_title(f"({chr(97+k)}) {name}",loc="left",fontweight="bold",fontsize=9,pad=5)
        ax.set(xlim=(.45,12.55),ylim=(0,18),xticks=x,yticks=[0,4,8,12,16])
        if k>=2:
            ax.set_xlabel("Selected panel (1-12)")
        if k%2==0:
            ax.set_ylabel("Counter-dimension bound")
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",color="#E3E6E9",linewidth=.5,zorder=0)
        ax.set_axisbelow(True)
        ax.tick_params(length=2.5,width=.6)
    handles=[Line2D([],[],ls="",marker="D",color=INK,markersize=3.8,label="Lower bound (unchanged)"),
             Line2D([],[],ls="",marker="o",color=GRAY,markerfacecolor="white",markersize=4,label="Original upper"),
             Line2D([],[],ls="",marker="s",color=BLUE,markersize=3.8,label="Enhanced upper")]
    fig.legend(handles=handles,loc="upper center",bbox_to_anchor=(.53,.987),ncol=2,
               frameon=False,fontsize=8,columnspacing=1.6,handletextpad=.45)
    export(fig,"search_bounds")


def plot_contrast(details, pair):
    chosen=[pair["panel_a"],pair["panel_b"]]
    fig,axs=plt.subplots(1,2,figsize=(158*MM,102*MM))
    fig.subplots_adjust(left=.09,right=.98,top=.72,bottom=.18,wspace=.20)
    source_rows=[]
    summaries=[]
    for k,(panel,ax) in enumerate(zip(chosen,axs)):
        detail=next(d for d in details if d["graph"]==panel["graph"] and d["panel_index"]==panel["panel_index"])
        buckets=sorted((int(mask),count) for mask,count in detail["incidence_histogram"].items())
        assert len(buckets)==11
        matrix=np.array([[int(bool(mask&(1<<i))) for mask,count in buckets] for i in range(10)])
        assert sum(count for mask,count in buckets)==panel["full_union"]
        ax.pcolormesh(np.arange(12)-.5,np.arange(11)-.5,matrix,
                      cmap=ListedColormap(["white",DARKBLUE]),vmin=0,vmax=1,
                      shading="flat",edgecolors="#BAC5CE",linewidth=.45,rasterized=False)
        ax.set_aspect("equal")
        ax.set(xlim=(-.5,10.5),ylim=(9.5,-.5))
        ax.set_xticks(range(11),[str(count) for mask,count in buckets])
        ax.set_yticks(range(10),range(1,11))
        ax.set_xticks(np.arange(-.5,11,1),minor=True)
        ax.set_yticks(np.arange(-.5,10,1),minor=True)
        ax.tick_params(which="both",length=0,pad=3)
        ax.set_ylabel("Panel-row position")
        ax.set_xlabel("Records per incidence group ($h_A$)\nColumns sorted by incidence mask",labelpad=7)
        for spine in ax.spines.values():
            spine.set_linewidth(.6)
            spine.set_color("#89959E")
        xcenter=(ax.get_position().x0+ax.get_position().x1)/2
        fig.text(xcenter,.845,f"({chr(97+k)}) ca-GrQc, panel {panel['panel_index']}",
                 ha="center",fontsize=9,fontweight="bold")
        fig.text(xcenter,.786,f"Uncapped exact loads: {panel['uncapped_hunter_exact_load_masks']:,}/1,024\n"
                 f"Refusals at $B={panel['capacity']}$: {panel['hunter_refusals']}/{panel['feasible_requests']}",
                 ha="center",va="center",fontsize=8.3,linespacing=1.5)
        for column,(mask,count) in enumerate(buckets,1):
            for i in range(10):
                source_rows.append({"graph":panel["graph"],"archive_index":panel["panel_index"],
                                    "column":column,"incidence_mask":mask,"records_in_group_h_A":count,
                                    "panel_row_one_based":i+1,"requires_record":int(matrix[i,column-1])})
        summaries.append({key:panel[key] for key in ("graph","panel_index","full_union","capacity",
                          "incidence_histogram_buckets","nonzero_overlap_pairs","uncapped_hunter_exact_load_masks",
                          "capped_hunter_exact_load_masks","feasible_requests","hunter_refusals")})
    fig.legend(handles=[Patch(facecolor="white",edgecolor="#89959E",label="Does not require record (0)"),
                        Patch(facecolor=DARKBLUE,edgecolor=DARKBLUE,label="Requires record (1)")],
               loc="upper center",bbox_to_anchor=(.53,.985),ncol=2,frameon=False,fontsize=8,
               handlelength=1.2,columnspacing=1.5)
    export(fig,"incidence_contrast")
    save_csv(OUT/"incidence_contrast.csv",source_rows)
    save_csv(REV/"incidence_contrast_summary.csv",summaries)


def tables(graphs,panels,searchrows):
    graph_rows=[]
    search_rows=[]
    for graph,name in GRAPHS:
        g=next(g for g in graphs if g["graph"]==graph)
        ps=[p for p in panels if p["graph"]==graph]
        rs=[r for r in searchrows if r["graph"]==graph]
        assert len(ps)==len(rs)==12
        graph_rows.append({"graph":name,"source_graph":graph,"n":g["n"],
                           "undirected_edges":g["undirected_edges"],"degree_mean":g["degree_mean"],
                           "degree_max":g["degree_max"],"primary_union_min":min(p["full_union"] for p in ps),
                           "primary_union_max":max(p["full_union"] for p in ps),
                           "histogram_buckets_min":min(p["incidence_histogram_buckets"] for p in ps),
                           "histogram_buckets_max":max(p["incidence_histogram_buckets"] for p in ps)})
        search_rows.append(search_summary(name,rs))
    search_rows.append(search_summary("All panels",searchrows))
    assert search_rows[-1]["old_closed"]==16 and search_rows[-1]["new_closed"]==21
    assert search_rows[-1]["improved_uppers"]==22 and search_rows[-1]["panels"]==48
    save_csv(REV/"graph_description_table.csv",graph_rows)
    save_csv(REV/"search_summary_table.csv",search_rows)
    text=[r"% Generated from completed records by scripts/plot_supplement.py.",
          r"\begin{table}[htbp]",r"\centering\small",r"\setlength{\tabcolsep}{4pt}",
          r"\caption{Structural description of the four source patterns and their primary ten-row panels. Edges are unique undirected off-diagonal support pairs; degrees exclude self-loops. Union and incidence-bucket ranges are over the twelve cold-cache primary panels of each graph.}",
          r"\label{tab:graph_description}",r"\begin{tabular}{lrrrrcc}",r"\toprule",
          r"Graph & Vertices & Edges & \shortstack{Mean\\degree} & \shortstack{Max\\degree} & \shortstack{Union\\range} & \shortstack{Bucket\\range}\\",r"\midrule"]
    for r in graph_rows:
        text.append(f"{r['graph']} & {r['n']:,} & {r['undirected_edges']:,} & {r['degree_mean']:.2f} & "
                    f"{r['degree_max']} & {r['primary_union_min']}--{r['primary_union_max']} & "
                    f"{r['histogram_buckets_min']}--{r['histogram_buckets_max']}"+r"\\")
    text += [r"\bottomrule",r"\end{tabular}",r"\end{table}","",r"\begin{table}[htbp]",r"\centering\small",
             r"\setlength{\tabcolsep}{4pt}",
             r"\caption{Calibration of the primary dimension bounds with exact maximum-clique search on the same two-trade graph and deterministic upper-bound restarts. Closed counts denote equal lower and upper bounds; improved uppers count panels. All 48 clique searches completed, no lower bound increased, and no stage timed out. A maximum clique is not in general the counter dimension.}",
             r"\label{tab:search_calibration}",r"\begin{tabular}{lrrrrrr}",r"\toprule",
             r"Graph & Panels & \shortstack{Old\\closed} & \shortstack{New\\closed} & \shortstack{Upper\\improved} & \shortstack{Old max\\gap} & \shortstack{New max\\gap}\\",r"\midrule"]
    for r in search_rows:
        if r["graph"]=="All panels":
            text.append(r"\midrule")
        text.append(f"{r['graph']} & {r['panels']} & {r['old_closed']} & {r['new_closed']} & "
                    f"{r['improved_uppers']} & {r['old_max_gap']} & {r['new_max_gap']}"+r"\\")
    text += [r"\bottomrule",r"\end{tabular}",r"\end{table}",""]
    (REV/"generated_tables.tex").write_text("\n".join(text),encoding="utf-8")
    return graph_rows,search_rows


def search_summary(name,rows):
    before=[r["original_upper"]-r["lower"] for r in rows]
    after=[r["enhanced_upper"]-r["lower"] for r in rows]
    return {"graph":name,"panels":len(rows),"old_closed":sum(x==0 for x in before),
            "new_closed":sum(x==0 for x in after),
            "improved_uppers":sum(r["enhanced_upper"]<r["original_upper"] for r in rows),
            "old_max_gap":max(before),"new_max_gap":max(after),
            "old_median_gap":statistics.median(before),"new_median_gap":statistics.median(after),
            "old_sum_gap":sum(before),"new_sum_gap":sum(after)}


def main():
    OUT.mkdir(exist_ok=True)
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.2,"axes.labelsize":8.5,
                         "xtick.labelsize":8,"ytick.labelsize":8,"axes.linewidth":.65,
                         "pdf.fonttype":42,"ps.fonttype":42,"savefig.transparent":False})
    sources=[SEARCH/"results.json",SEARCH/"receipt.json",DESC/"graphs.json",DESC/"panels.json",
             DESC/"panel_details.json",DESC/"illustrative_contrast.json",ROOT/"study"/"admission"/"results.json.gz"]
    searched=load(sources[0])["panels"]
    receipt=load(sources[1])
    graphs,panels,details,contrasts=[load(path) for path in sources[2:6]]
    with gzip.open(sources[-1],"rt",encoding="utf-8") as stream:
        frozen=json.load(stream)
    assert receipt["status"]=="complete" and receipt["clique_completed"]==48
    assert receipt["lower_improved"]==0 and receipt["clique_timeouts"]==receipt["upper_timeouts"]==0
    assert len(searched)==48
    assert receipt["outputs"]["results.json"]==sha(sources[0])
    rows=[]
    for graph,name in GRAPHS:
        selected=sorted([r for r in searched if r["graph"]==graph],key=lambda r:r["index"])
        for ordinal,r in enumerate(selected,1):
            old=next(x for x in frozen["sources"][graph]["rows"] if x["index"]==r["index"] and
                     x["order"]=="rcm" and not x["warm"] and x["quarter"]==2)
            assert old["lower"]==r["frozen_lower"]==r["dimension_lower"]
            assert old["upper"]==r["frozen_upper"]>=r["dimension_upper"]>=r["dimension_lower"]
            rows.append({"graph":graph,"display_graph":name,"selected_panel":ordinal,"archive_index":r["index"],
                         "lower":r["dimension_lower"],"original_upper":r["frozen_upper"],
                         "enhanced_upper":r["dimension_upper"],"clique_search_status":r["lower_search"]["status"],
                         "upper_search_status":r["upper_search"]["status"]})
    save_csv(OUT/"search_bounds.csv",rows)
    plot_search(rows)
    assert len(contrasts)==1
    pair=contrasts[0]
    assert pair["panel_a"]["panel_index"]==284 and pair["panel_b"]["panel_index"]==371
    assert pair["panel_a"]["graph"]==pair["panel_b"]["graph"]=="ca-GrQc.tar.gz"
    plot_contrast(details,pair)
    graph_rows,search_rows=tables(graphs,panels,rows)
    summaries={"graph_description":graph_rows,"search_summary":search_rows,
               "contrast_selection_rule":pair["selection"],"contrast_interpretation":pair["interpretation"]}
    (REV/"supplement_plot_statistics.json").write_text(json.dumps(summaries,indent=2)+"\n",encoding="utf-8")
    all_row=search_rows[-1]
    notes=f'''# Supplementary figure captions and table notes

## search_bounds

**Caption.** Calibration of all 48 primary ten-row dimension intervals. Black diamonds show the unchanged certified lower bound; open grey circles show the original constructive upper bound; blue squares show the enhanced verified upper bound. The paired bounds are offset horizontally within a selected panel for visibility. All 48 maximum-clique searches on the complete two-trade graph terminated without timeout and confirmed the original clique numbers. Deterministic upper-bound restarts reduced the upper count on 22 panels and increased closed intervals from 16 to 21. Neither a graph clique optimum nor a constructive upper count is an exact dimension unless the bounds coincide. Selected-panel ordinals are 1–12; CSV files preserve archive indices. These are deterministic bounds, not confidence intervals.

## incidence_contrast

**Caption.** A retrospective descriptive comparison of ca-GrQc primary panels with archive indices 284 and 371. Columns are the eleven distinct nonempty record-incidence masks, sorted by their integer mask value; rows are the ten panel-row positions. A dark cell means that the row requires the records in that column's group, and a white cell means that it does not. Tick labels below columns give the number of records in the group, h_A, not the number of rows sharing one record. Both panels have eleven incidence groups and thirteen nonzero pair-overlap edges, yet their incidence patterns and multiplicities differ. The uncapped Hunter tree expression gives exact loads for 1,024/1,024 and 736/1,024 requests, respectively; the capped expression gives exact loads for 1,024/1,024 and 763/1,024. At capacities 11 and 13, their false refusals are 0/212 and 18/143 feasible requests. The pair was selected after inspection under the recorded rule: same graph, same incidence-group count and nonzero-overlap-pair count, opposite Hunter decision exactness, then smallest relative union-size difference. Other properties and capacities differ, so this is not a controlled or causal comparison.

## Aggregate search statistics

- Original median dimension-bound gap: {all_row['old_median_gap']}; enhanced median gap: {all_row['new_median_gap']}.
- Original sum of gaps over all 48 panels: {all_row['old_sum_gap']}; enhanced sum: {all_row['new_sum_gap']}.
- Original maximum gap: {all_row['old_max_gap']}; enhanced maximum gap: {all_row['new_max_gap']}.
- Upper improvements: 22/48; closed intervals: 16/48 to 21/48; 27 remain unresolved.
- Lower improvements: 0/48; exact maximum-clique searches completed: 48/48; timeouts: zero in both stages.
- This figure reuses completed server results. The plotting script runs no experiment, search or fit.

## Tables and source data

`generated_tables.tex` contains two self-contained table environments with labels `tab:graph_description` and `tab:search_calibration`. Graph degrees exclude self-loops; edge counts are unique undirected off-diagonal support pairs. The primary union and incidence-group ranges cover twelve cold-cache primary panels per graph. Graph and search table CSVs and `supplement_plot_statistics.json` retain unrounded values where appropriate.

The graph-description and contrast analyses are retrospective summaries of the existing inputs. Their role is descriptive explanation, not independent confirmation on new graphs. The upper-search data are a separately protocolled additional analysis and do not replace frozen historical results.
'''
    (REV/"plot_notes.md").write_text(notes,encoding="utf-8")
    paths=[OUT/(stem+suffix) for stem in ("search_bounds","incidence_contrast") for suffix in (".pdf",".png",".csv")]
    paths += [REV/name for name in ("generated_tables.tex","graph_description_table.csv","search_summary_table.csv",
                                    "incidence_contrast_summary.csv","supplement_plot_statistics.json","plot_notes.md")]
    manifest={"script":"scripts/plot_supplement.py","script_sha256":sha(__file__),
              "inputs":{str(p.relative_to(ROOT)):sha(p) for p in sources},
              "outputs":{str(p.relative_to(ROOT)):sha(p) for p in paths},
              "software":{"python":platform.python_version(),"numpy":np.__version__,"matplotlib":matplotlib.__version__},
              "search_transform":"All 48 primary cells, sorted by archive index within graph; old/new bounds without aggregation; horizontal offsets only for visibility",
              "contrast_transform":"Recorded retrospective pair, all eleven nonempty masks each, numeric mask sort; binary membership matrix; column tick=histogram bucket record count",
              "tables":"Unique undirected edge and degree descriptors from graphs.json; per-graph min/max over all twelve primary panels; search counts and integer gaps over completed calibration records",
              "uncertainty":"None: deterministic finite results and bounds; no smoothing, randomization or confidence intervals",
              "selection_rule":pair["selection"],"interpretation":pair["interpretation"],
              "export":{"width_mm":158,"png_dpi":400,"pdf_fonts":"TrueType embedded","background":"opaque white"},
              "journal":"General manuscript figures; no target-journal compliance asserted"}
    (OUT/"plot_provenance.json").write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(summaries,indent=2))


if __name__=="__main__":
    main()
