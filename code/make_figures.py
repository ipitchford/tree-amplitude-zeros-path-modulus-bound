"""Reproduce the manuscript figures from their stated geometric formulae."""
from pathlib import Path
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent.parent / "figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.titlesize": 12, "axes.labelsize": 10,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False,
})
ROOT, MID, LEAF, INK = "#6D3D72", "#B46539", "#287D78", "#332E35"

def direction(theta):
    return np.array([math.sin(2*theta), math.cos(2*theta)])

def draw(ax, eps, title, value, extension=False):
    ax.scatter([0], [0], s=85, c=ROOT, zorder=5)
    ax.annotate("o", (0,0), xytext=(-12,3), textcoords="offset points", color=INK)
    for j in range(3):
        theta=j*math.pi/3
        middle=direction(theta)
        ax.plot([0,middle[0]],[0,middle[1]],color=INK,lw=1.25,zorder=1)
        ax.scatter(*middle,s=50,c=MID,zorder=5)
        ax.annotate(f"v{j}", middle, xytext=(5,-9),textcoords="offset points",color=INK)
        # Draw the longer edge first so the shorter one remains distinguishable.
        for k,offset in [(2,-eps),(1,eps)]:
            leaf=middle+k*direction(theta+math.pi/6+offset)
            ax.plot([middle[0],leaf[0]],[middle[1],leaf[1]],
                    color=LEAF,lw=1.7 if k==1 else 1.05,
                    linestyle="-" if k==1 else (0,(3,2)),zorder=2)
            is_extension_vertex = extension and j == 0 and k == 2
            ax.scatter(*leaf,s=42,c=MID if is_extension_vertex else LEAF,zorder=6,edgecolors="white",linewidths=.5)
            ax.annotate(f"w{j},{k}",leaf,xytext=(5,4),textcoords="offset points",fontsize=8,color=INK)
            if is_extension_vertex:
                f0 = 13821/31250
                f1 = 729513*math.sqrt(3)/100000 + 66381*math.sqrt(19)/500000
                eta = -2*f0/(f1+math.sqrt(f1*f1-8*f0*f0))
                end = leaf+direction(theta+math.pi/6-eps+math.atan(eta))
                ax.plot([leaf[0],end[0]],[leaf[1],end[1]],color=LEAF,lw=1.7,zorder=2)
                ax.scatter(*end,s=42,c=LEAF,zorder=6,edgecolors="white",linewidths=.5)
                ax.annotate("t",end,xytext=(5,4),textcoords="offset points",fontsize=8,color=INK)
    ax.set_title(title,loc="left",fontweight="bold",color=INK,pad=12)
    ax.text(.02,.02,value,transform=ax.transAxes,fontsize=11,color=ROOT,
            bbox=dict(facecolor="white",edgecolor="none",alpha=.95,pad=4))
    ax.set_aspect("equal")
    ax.set_xlim(-3.4,2.4);ax.set_ylim(-3.0,4.1 if extension else 2.7)
    ax.set_xlabel("x");ax.set_ylabel("z")
    ax.tick_params(length=2,colors="#777077")
    ax.spines["bottom"].set_color("#C5BFC8");ax.spines["left"].set_color("#C5BFC8")
    ax.grid(alpha=.12,color=INK,linewidth=.5)

fig,axes=plt.subplots(1,2,figsize=(10.2,5.0),layout="constrained")
draw(axes[0],0,"A. Ten vertices",r"$\mathcal{A}=0$")
draw(axes[1],.5*math.acos(.9),"B. Eleven vertices; no crossings",
     r"$\mathcal{A}=0$", extension=True)
fig.savefig(OUT/"ten_vertex_configurations.pdf",bbox_inches="tight")
fig.savefig(OUT/"ten_vertex_configurations.png",dpi=190,bbox_inches="tight")
plt.close(fig)

x=np.linspace(0,.7,1000)
y=7.5*(1+x)*(16*x**4+4*x**3+x*x-6*x+1)
xminus=(-1+3*math.sqrt(5)-math.sqrt(-50+26*math.sqrt(5)))/16
xplus=(-1+3*math.sqrt(5)+math.sqrt(-50+26*math.sqrt(5)))/16
fig,ax=plt.subplots(figsize=(7,3.3),layout="constrained")
ax.axhspan(-1,1,color=LEAF,alpha=.13,label=r"$|\mathcal{A}|<1$")
ax.axhline(0,color=INK,lw=.8)
ax.plot(x,y,color=ROOT,lw=2,label="Five subdivided arms")
ax.scatter([xminus,xplus,.5],[0,0,-45/16],color=MID,zorder=4)
ax.annotate(r"$x_-$",(xminus,0),xytext=(-13,10),textcoords="offset points")
ax.annotate(r"$x_+$",(xplus,0),xytext=(3,10),textcoords="offset points")
ax.annotate(r"$-45/16$",(.5,-45/16),xytext=(7,-17),textcoords="offset points",color=MID)
ax.set_xlim(0,.65);ax.set_ylim(min(y)-.7,9)
ax.set_xlabel(r"Leaf rotation parameter $x=b^2$")
ax.set_ylabel(r"Real amplitude $\mathcal{A}_{S_5}$")
ax.legend(frameon=False,loc="upper right")
ax.grid(alpha=.14)
fig.savefig(OUT/"five_arm_family.pdf",bbox_inches="tight")
fig.savefig(OUT/"five_arm_family.png",dpi=190,bbox_inches="tight")
plt.close(fig)
print("Reproduced both figures.")
