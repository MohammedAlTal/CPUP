"""Render measured input links and hidden associations as separate, crossing-free networks."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import networkx as nx
import pandas as pd

from ..cross_panel_review.endpoint_groups import endpoint_groups
from ..program_repeatability.program_labels import PROGRAM_LABELS
from .display_edges import display_edges
from .panel_positions import COLORS, panel_positions


def plot_program_graphs(consensus, conditional, output_dir):
    """Route measured links as two fans and draw each signed hidden component in its own space."""
    groups = endpoint_groups().endpoint_group.to_dict()
    center_ids = ("glycolytic_enzymes", "g1s_replication")
    hidden = set(groups) - set(center_ids)
    selected = display_edges(pd.read_csv(consensus), groups)
    observed = pd.read_csv(conditional).query("shown")
    out = Path(output_dir)
    out.mkdir(exist_ok=True, parents=True)
    labels = dict(PROGRAM_LABELS, lysosome_vatpase_tfeb="Lysosome/V-ATPase",
                  ribosome_biogenesis_nucleolar="Ribosome biogenesis", unfolded_protein_response="Unfolded protein",
                  mitochondrial_ribosome="Mito. ribosome", oxphos_complex_V="ATP synthase")
    ink, positive, negative = "#243238", "#287568", "#AD3F49"
    max_weight = selected.mean_abs_weight.max()
    style = {"font.family": "DejaVu Sans", "text.color": ink, "svg.fonttype": "none", "svg.hashsalt": "program-components"}
    with plt.rc_context(style):
        for dataset, title, n_pairs in [("norman","Norman · K562 activation",104), ("wessels","Wessels · THP-1 knockdown",136)]:
            fig = plt.figure(figsize=(12.55, 7.20))
            fig.text(.047,.949,title, fontsize=17, weight="bold", va="center")
            fig.text(.955,.949,f"{n_pairs} gene pairs  ·  30 hidden programs", ha="right",va="center",fontsize=10,color="#566766")
            links = observed.loc[observed.dataset.eq(dataset)]
            edges = selected.loc[selected.dataset.eq(dataset)]
            graph = nx.from_pandas_edgelist(edges, "source", "target")
            pos = panel_positions(dataset, graph)
            axes = [fig.add_axes(area) for area in ((.045,.731,.91,.124),(.045,.292,.91,.321),(.045,.104,.91,.118))]
            for ax in axes:
                ax.set_axis_off()
            top, main, other = axes
            fig.text(.047,.880,"Measured scores and their forecast targets", fontsize=11, weight="semibold")
            fig.text(.047,.643,"Associations among hidden programs", fontsize=11, weight="semibold")
            fig.text(.047,.244,"Other modeled programs", fontsize=10, weight="semibold",color="#586562")
            for y in (.700,.275):
                fig.add_artist(Line2D([.045,.955],[y,y],transform=fig.transFigure,color="#DADEDB",lw=.8))
            for j, center in enumerate(center_ids):
                subset = links.loc[links.measured.eq(center)].sort_values("conditional_mae_gain", ascending=False)
                available = list(subset.panel_id)
                x = .98 + 5.95*j
                positions = {center: (x,.52), **{v:(x+2.12,y) for v,y in zip(available,[.81,.23])}}
                panel = nx.Graph([(center, target) for target in available])
                nx.draw_networkx_edges(panel, positions, ax=top, edge_color="#A36929", width=1.55, arrows=False)
                nx.draw_networkx_nodes(panel, positions, nodelist=[center], node_color="#945B20", node_shape="D",
                                       node_size=59, linewidths=.65, edgecolors="white", ax=top)
                top.annotate(labels[center], positions[center], xytext=(-7,0),textcoords="offset points",
                             ha="right",va="center",fontsize=9.3,weight="semibold")
                for row in subset.itertuples():
                    xx,yy = positions[row.panel_id]
                    nx.draw_networkx_nodes(panel, positions, nodelist=[row.panel_id], node_color=COLORS[groups[row.panel_id]],
                                           node_size=54, linewidths=.65,edgecolors="white",ax=top)
                    top.annotate(labels[row.panel_id],(xx,yy),xytext=(7,0),textcoords="offset points",
                                 va="center",fontsize=9.1)
            top.set(xlim=(-.38,11.97),ylim=(-.03,1.08))
            for e in edges.itertuples():
                w = e.mean_abs_weight / max_weight
                nx.draw_networkx_edges(graph, pos, edgelist=[(e.source,e.target)],ax=main,arrows=False,
                                       edge_color=positive if e.sign>0 else negative, width=.9+1.9*w,
                                       alpha=.40+.57*w,style="solid" if e.sign>0 else (0,(3.1,1.7)))
            above = {"norman": {"proteasome_core", "purine_synthesis", "translation_initiation_elongation",
                                "chromosome_condensation_cohesion"},
                     "wessels": {"dna_replication_fork", "mitochondrial_ribosome"}}
            for node, (x,y) in pos.items():
                nx.draw_networkx_nodes(graph,pos,nodelist=[node],node_size=55,node_color=COLORS[groups[node]],
                                       edgecolors="white",linewidths=.75,ax=main)
                offset = 6 if node in above[dataset] else -6
                if dataset == "norman" and node == "pyrimidine_dntp_synthesis":
                    offset = -10
                main.annotate(labels[node],(x,y),xytext=(0,offset),textcoords="offset points",va="bottom" if offset>0 else "top",
                              ha="center",fontsize=8.8)
            main.set(xlim=(-.34,12.05),ylim=(-.03,4.05))
            others = sorted(hidden-set(graph)-set(links.panel_id), key=lambda p: labels[p])
            cols = (len(others)+1)//2
            for i, node in enumerate(others):
                x,y = i%cols, 1-i//cols
                other.scatter(x,y,s=33,edgecolors="none",color=COLORS[groups[node]])
                other.annotate(labels[node], (x,y),xytext=(6,0),textcoords="offset points",va="center",fontsize=8.15)
            other.set(xlim=(-.04,cols-.02),ylim=(-.62,1.62))
            short_groups = ["Cell cycle and DNA repair","Respiration and mitochondria","Metabolism","RNA and translation","Stress response","Degradation"]
            names = ["Cell cycle / repair","Respiration","Metabolism","RNA / translation","Stress","Degradation"]
            handles = [Line2D([],[],marker="o",ls="",mec="none",ms=5,color=COLORS[g],label=n) for g,n in zip(short_groups,names)]
            fig.legend(handles=handles,loc="center",bbox_to_anchor=(.50,.067),ncols=6,frameon=False,
                       handletextpad=.25,columnspacing=1.25,fontsize=8.3)
            edge_key = [Line2D([],[],color=positive,lw=2,label="Positive"),Line2D([],[],color=negative,
                        lw=1.7,ls=(0,(3.1,1.7)),label="Negative")]
            fig.legend(handles=edge_key,loc="center right",bbox_to_anchor=(.961,.650),frameon=False,ncols=2,
                       handlelength=2.5,handletextpad=.5,columnspacing=1.25,fontsize=8.5)
            fig.savefig(out/f"{dataset}-program-graph.png",dpi=235,facecolor="white")
            fig.savefig(out/f"{dataset}-program-graph.svg",metadata={"Date": None})
            plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--consensus", type=Path, default=Path("results/cross_panel_graph_review/graph-consensus.csv"))
    parser.add_argument("--conditional", type=Path, default=Path("results/cross_panel_review/conditional-links.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/cross_panel_graph_review/figures"))
    args = parser.parse_args()
    plot_program_graphs(args.consensus, args.conditional, args.output_dir)
