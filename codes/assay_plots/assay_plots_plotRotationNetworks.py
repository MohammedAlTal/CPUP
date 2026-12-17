"""Route leading measured panels to six hidden RNA groups on noncrossing branches."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import networkx as nx
import numpy as np
import pandas as pd

from .panel_labels import ASSAYS, GROUPS, SCREENS


def plot_rotation_networks(leaders_path, scores_path, output_dir):
    """Route each measured panel to its best-ranked groups, with labels outside the edge corridor."""
    leaders = pd.read_csv(leaders_path)
    keys = ["dataset","model","assay","endpoint_group"]
    winners = leaders.loc[leaders.model.eq("ensemble") & leaders.endpoint_group.isin(GROUPS), [*keys, "unique_leader"]]
    scores = pd.read_csv(scores_path)
    winners = winners.merge(scores[[*keys,"percent_gain"]], on=keys, validate="one_to_one")
    if len(winners) != 12 or winners.duplicated(["dataset","endpoint_group"]).any() or not winners.assay.isin(ASSAYS).all():
        raise ValueError("Expected six supported group leaders per screen.")
    strength = max(winners.percent_gain.abs().max(), .001)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    style = {"text.color":"#213337", "font.family":"DejaVu Sans", "svg.fonttype":"none",
             "svg.hashsalt":"watson-panel-rotation-fans"}
    with plt.rc_context(style):
        for dataset, (title, cohort, n_pairs) in SCREENS.items():
            subset = winners.loc[winners.dataset.eq(dataset)].copy()
            source_ids = [p for p in ASSAYS if p in set(subset.assay)]
            subset["source_index"] = subset.assay.map({p:i for i,p in enumerate(source_ids)})
            subset["group_index"] = subset.endpoint_group.map({g:i for i,g in enumerate(GROUPS)})
            subset = subset.sort_values(["source_index","group_index"])
            nodes = {}
            y = 0
            for source, part in subset.groupby("assay",sort=False):
                ys = y + np.arange(len(part), dtype=float)
                nodes[source] = (.37,-float(ys.mean()))
                nodes.update({g:(.59,-float(pos)) for g,pos in zip(part.endpoint_group,ys)})
                y += len(part) + .53
            fig = plt.figure(figsize=(10.15,5.95))
            ax = fig.add_axes([.032,.187,.935,.587])
            ax.set_axis_off()
            graph = nx.Graph()
            graph.add_nodes_from(nodes)
            graph.add_edges_from(zip(subset.assay,subset.endpoint_group))
            fig.text(.050,.930,f"{title} · {cohort}",fontsize=16,weight="bold")
            fig.text(.050,.867,"Best observed panel for each hidden RNA group",fontsize=11.1,color="#526466")
            fig.text(.949,.936,f"{n_pairs} held-out pairs",ha="right",fontsize=9.5,color="#536265")
            for x, text, align in [(.364,"Measured panel","right"),(.605,"Hidden group","left"),(.951,"Gain (%)","right")]:
                fig.text(x,.804,text,ha=align,fontsize=9.3,weight="semibold")
            for row in subset.itertuples():
                p, g = row.assay, row.endpoint_group
                color = ASSAYS[p][1]
                magnitude = abs(row.percent_gain)/strength
                gap_supported = bool(row.unique_leader)
                nx.draw_networkx_edges(graph,nodes,edgelist=[(p,g)],ax=ax,arrows=False,edge_color=color,
                                       width=1.0+2.4*magnitude,alpha=.54+.38*magnitude,
                                       style="solid" if gap_supported else (0,(3.5,2.1)))
                xx, yy = nodes[g]
                nx.draw_networkx_nodes(graph,nodes,nodelist=[g],ax=ax,node_size=63,node_color="white",
                                       edgecolors=color,linewidths=1.5)
                ax.annotate(GROUPS[g][1],(xx,yy),xytext=(8,0),textcoords="offset points",fontsize=10.2,
                            ha="left",va="center")
                ax.text(.968,yy,f"{row.percent_gain:+.1f}".replace("-","−"),ha="right",va="center",
                        fontsize=10.1,fontweight="semibold",color=color)
            for p in source_ids:
                nx.draw_networkx_nodes(graph,nodes,nodelist=[p],ax=ax,node_size=65,node_shape="D",
                                       node_color=ASSAYS[p][1],linewidths=.85,edgecolors="white")
                ax.annotate(ASSAYS[p][0],nodes[p],xytext=(-8,0),textcoords="offset points",
                            ha="right",va="center",fontsize=10.8,fontweight="semibold",color=ASSAYS[p][1])
            ymin=min(coords[1] for coords in nodes.values())
            ax.set(xlim=(0,1),ylim=(ymin-.50,.50))
            classes = subset.unique_leader.unique().tolist()
            handles = []
            if True in classes:
                handles.append(Line2D([],[],color="#546266",lw=2.3,label="Separated from every alternative"))
            if False in classes:
                handles.append(Line2D([],[],color="#546266",lw=2.3,ls=(0,(3.5,2.1)),label="Other panels also plausible"))
            fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.51,.087),ncols=len(handles),
                       frameon=False,handlelength=3.2,fontsize=9)
            fig.text(.5,.060,"Width shows error reduction from parent-only predictions.",ha="center",fontsize=8.9,color="#526466")
            fig.savefig(out/f"{dataset}-panel-group-network.png",dpi=260,facecolor="white")
            fig.savefig(out/f"{dataset}-panel-group-network.svg",metadata={"Date":None})
            plt.close(fig)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--leaders",type=Path,default=Path("results/rotation_review/group-leaders.csv"))
    parser.add_argument("--scores",type=Path,default=Path("results/rotation_review/assay-group-gains.csv"))
    parser.add_argument("--output-dir",type=Path,default=Path("results/rotation_review/figures"))
    args=parser.parse_args()
    plot_rotation_networks(args.leaders,args.scores,args.output_dir)
