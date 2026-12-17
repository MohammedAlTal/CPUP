"""Plot measured marker eligibility for all shared manual programs."""
import argparse
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt


def main() -> None:
    """Draw domain-grouped bars with exact numerator, denominator and review status."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--review", type=Path, default=Path("results/shared_program_definitions/panel-review.csv"))
    parser.add_argument("--output", type=Path, default=Path("results/shared_program_definitions"))
    args = parser.parse_args()
    with args.review.open() as stream:
        rows = list(csv.DictReader(stream))
    teal, ink, pale, amber, red = "#17736C", "#1B2A39", "#E5D5B9", "#875213", "#A03532"
    columns = (["Cell cycle and DNA maintenance", "Metabolism and organelles"],
               ["Stress and proteostasis", "RNA and protein synthesis", "Transcriptional responses"])
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none", "svg.hashsalt": "cdse-manual-review"})
    fig, axes = plt.subplots(1, 2, figsize=(16, 9.7))
    fig.subplots_adjust(left=.028, right=.978, top=.815, bottom=.071, wspace=.065)
    fig.text(.028,.956,"Marker coverage across 39 shared manual programs", fontsize=24, weight="bold", color=ink)
    fig.text(.028,.913,"The two screens use identical retained markers. Each bar compares the retained count with the source intersection.", fontsize=13.1, color=ink)
    fig.text(.028,.871,"TEAL  retained markers",color=teal,fontsize=11,weight="bold")
    fig.text(.251,.871,"SAND  shared markers removed",color=amber,fontsize=11,weight="bold")
    fig.text(.530,.871,"Priority  biological review",color=amber,fontsize=11,weight="bold")
    fig.text(.775,.871,"Fail  fewer than four retained",color=red,fontsize=11,weight="bold")
    for ax, domains in zip(axes, columns):
        ax.set_xlim(0, 220)
        ax.set_ylim(25, -.4)
        ax.set_axis_off()
        ax.text(0,-.28,"Program",fontsize=10,weight="bold",color=ink)
        ax.text(111,-.28,"Marker count",fontsize=10,weight="bold",color=ink)
        ax.text(169,-.28,"Kept / shared",fontsize=9.5,weight="bold",color=ink)
        ax.text(201,-.28,"Review",fontsize=9.5,weight="bold",color=ink)
        y=.58
        for domain in domains:
            ax.add_patch(plt.Rectangle((0,y-.36),220,.83,color="#ECF1F0",lw=0))
            ax.text(1.4,y+.07,domain,va="center",fontsize=11,color="#184E53",weight="bold")
            y+=1.02
            for r in sorted((r for r in rows if r["domain"]==domain), key=lambda row: row["readout"]):
                n, share=int(r["n_eligible"]),int(r["shared_candidate_n"])
                passed=r["eligible_for_scoring"]=="True"
                color=teal if passed else red
                status="Fail" if not passed else ("Priority" if r["curation_priority"]=="priority" else "Routine")
                title=r["readout"].removesuffix(" transcripts").removesuffix(" marker")
                ax.text(1.2,y,title,va="center",fontsize=9.6,color=ink)
                ax.barh(y,share*.68,left=111,height=.42,color=pale)
                ax.barh(y,n*.68,left=111,height=.42,color=color)
                ax.text(171,y,f"{n} / {share}",va="center",fontsize=9.5,color=ink)
                ax.text(201,y,status,va="center",fontsize=8.5,color=red if not passed else amber if status=="Priority" else "#5A6570")
                y+=1
            y+=.2
    fig.text(.028,.025,"S controls included 2,425 Norman K562 and 142 Wessels THP-1 cells. Retained markers need 1 CPM, 5% detection, unique endogenous mapping and no direct targeting in either screen.",fontsize=9,color="#4A5962")
    args.output.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output/"marker-review.png",dpi=155,metadata={"Software":"CDSE"})
    fig.savefig(args.output/"marker-review.svg",metadata={"Date":None})
    plt.close(fig)


if __name__ == "__main__":
    main()
