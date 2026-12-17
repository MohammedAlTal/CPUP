from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

INK = "#173344"
BLUE = "#125579"
TEAL = "#007565"
PURPLE = "#774691"
ORANGE = "#B84E19"
MUTED = "#48606E"
RULE = "#D6E2E7"
PALE = "#EFF5F7"


def departure_canvas(tag, title, subtitle, color=BLUE):
    """Set a consistent print canvas in inches with a labeled study line."""
    fig = Figure(figsize=(15.6,8.9),facecolor="white")
    ax = fig.add_axes([0,0,1,1],xlim=(0,15.6),ylim=(0,8.9))
    ax.set_axis_off()
    ax.add_patch(Rectangle((.42,7.40),.075,1.14,fc=color,lw=0))
    ax.text(.70,8.36,tag.upper(),size=11.2,color=color,weight="bold")
    ax.text(.68,7.86,title,size=21.5,weight="bold",color=INK)
    ax.text(.70,7.44,subtitle,size=12,color=MUTED)
    return fig,ax
