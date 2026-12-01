"""Reproduce the two figures from the accompanying CSV files (matplotlib ≥3.7)."""
import csv
from pathlib import Path
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch, Rectangle


DATA = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output-dir", type=Path, default=DATA / "output",
                    help="Directory for generated PDF and PNG files (default: output beside the script).")
OUT = parser.parse_args().output_dir
OUT.mkdir(parents=True, exist_ok=True)
BLUE, PURPLE, GREEN = "#325672", "#80559B", "#298879"
TEAL, RUST, GRAPHITE = "#176B82", "#B45430", "#374E5C"
DASH = (0, (3.4, 2.2))
plt.rcParams.update({
    "font.family": ["Arial", "DejaVu Sans"], "font.size": 8, "pdf.fonttype": 42,
    "mathtext.fontset": "stixsans", "axes.spines.right": False, "axes.spines.top": False,
    "axes.edgecolor": "#677C83", "axes.labelcolor": "#213641", "axes.linewidth": .65,
    "xtick.color": "#344C57", "ytick.color": "#344C57", "text.color": "#16313F",
    "xtick.labelsize": 7, "ytick.labelsize": 7, "xtick.major.size": 2.6,
    "ytick.major.size": 2.6, "xtick.major.width": .65, "ytick.major.width": .65,
    "xtick.major.pad": 2.1, "ytick.major.pad": 2.1, "savefig.facecolor": "white",
})


def load(name):
    with (DATA/name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def save(fig, stem):
    fig.savefig(OUT/(stem+".pdf"))
    fig.savefig(OUT/(stem+".png"), dpi=600)
    plt.close(fig)


main = load("Figure_4_source_data.csv")
signed = load("Figure_S7_source_data.csv")
branches = ["high", "low (SCF threshold 1e-9 Ry)", "spin-unpolarized"]
functionals = ["PBE-D3(BJ)", "vdW-DF-cx"]

near_q = [-.02, -.01, 0]
energy = []
for branch in branches:
    selected = [r for r in main if r["panel"] == "a" and r["electronic_solution"] == branch]
    assert len(selected) == 3 and all(r["k_mesh"] == "3x3x1" for r in selected)
    by_q = {float(r["q_A"]): float(r["value"]) for r in selected}
    energy.append([by_q[q] for q in near_q])
diff = [1000*(lo-un) for lo, un in zip(energy[1], energy[2])]
assert [round(x,3) for x in diff] == [.326,.218,0]

def column(key):
    return [float(r[key]) for r in signed]

qs = column("q_A")
enc = column("encapsulated_deformation_meV_per_supercell")
une = column("unencapsulated_deformation_meV_per_supercell")
direct = column("interaction_change_meV_per_supercell")
force = dict(zip(qs, column("force_difference_eV_per_A")))
work = {float(r["q_A"]): float(r["minus_Simpson_work_meV_per_supercell"])
        for r in signed if r["minus_Simpson_work_meV_per_supercell"]}
assert qs == [-.1,-.05,-.02,-.01,0,.01,.02,.05,.1]
assert sorted(work) == [-.1,-.02,.02,.1]
assert max(abs(c-u-y) for c,u,y in zip(enc,une,direct)) < .00011
assert max(abs(-1000*q*(force[0]+4*force[q/2]+force[q])/6-work[q]) for q in work) < .000006
assert abs(force[0] - .37340226408601734) < 5e-9
assert (signed[-1]["encapsulated_job"], signed[-1]["unencapsulated_job"]) == ("29608234","29556139_7")
assert abs(direct[-1]-work[.10]-.00803) < .000001
assert round(100*abs(direct[-1]+1000*force[0]*qs[-1])/(1000*force[0]*abs(qs[-1])),2)==6.25
assert round(100*abs(direct[0]+1000*force[0]*qs[0])/(1000*force[0]*abs(qs[0])),2)==8.45

fig = plt.figure(figsize=(6.40, 3.80))
a = fig.add_axes([.103,.626,.359,.315])
b = fig.add_axes([.638,.626,.318,.315])
c = fig.add_axes([.103,.136,.359,.315])
d = fig.add_axes([.638,.136,.318,.315])
for label, x, y in [("a",.012,.967),("b",.533,.967),("c",.012,.498),("d",.533,.498)]:
    fig.text(x,y,label,weight="bold",fontsize=10.6,va="center")

# The nested markers visibly distinguish the nearly coincident low-moment and
# spin-unpolarized series, without jittering their shared abscissae.
a.fill_between(near_q,energy[0],energy[1],color=PURPLE,alpha=.13,lw=0)
a.plot(near_q,energy[0],color=BLUE,ls="-",lw=1.15,marker="o",ms=5.1,label="High moment")
a.plot(near_q,energy[1],color=PURPLE,ls=DASH,lw=1.05,marker="s",ms=4.4,mfc="white",mew=.9,label="Low moment")
a.plot(near_q,energy[2],color=GREEN,ls="none",marker="o",ms=2.2,label="Spin-unpolarized")
a.set(xlim=(-.0213,.0013),ylim=(-.32,8.05),xticks=near_q,xticklabels=["−0.02","−0.01","0"],
      yticks=[0,2,4,6,8],xlabel=r"$q$ (Å)",ylabel=r"$\Delta I$ (meV/supercell)")
a.legend(loc="lower left",bbox_to_anchor=(.018,.032),frameon=False,fontsize=6.4,handlelength=1.4,
         handletextpad=.45,labelspacing=.20,borderaxespad=.12,markerscale=.80)
ins = a.inset_axes([.645,.605,.315,.30])
ins.plot(near_q,diff,color="#4F6672",lw=.72,marker="o",ms=2.25)
ins.set(xlim=(-.0216,.0016),ylim=(-.027,.371),xticks=[-.02,0],xticklabels=["−0.02","0"],
        yticks=[0,.3],yticklabels=["0","0.3"])
ins.tick_params(length=1.4,width=.4,pad=.8,labelsize=5.2)
for spine in ins.spines.values():
    spine.set_visible(True)
    spine.set_color("#92A2A5")
    spine.set_linewidth(.45)
ins.set_xlabel(r"$q$ (Å)",fontsize=5.7,labelpad=-.1)
ins.text(.999,1.10,"Low − unpolarized (μeV/supercell)",ha="right",va="bottom",fontsize=5.6,
         transform=ins.transAxes)

for ax,key in ((b,"b"),(c,"c")):
    vals = [r for r in main if r["panel"]==key]
    assert len(vals)==2 and all(r["k_mesh"]=="4x4x1" for r in vals)
    assert all(float(r["q_A"])==(0 if key=="b" else -.02) for r in vals)
    by_func = {r["functional"]:float(r["value"]) for r in vals}
    assert set(by_func)==set(functionals)
    for i,(func,col) in enumerate(zip(functionals,(TEAL,RUST))):
        y = by_func[func]
        ax.bar(i,y,width=.48,facecolor=to_rgba(col,.22),edgecolor=col,lw=.85)
        ax.hlines(y,i-.24,i+.24,colors=col,lw=1.25)
        label = f"{y:.2f}" if key=="b" else f"{y:.3f}"
        ax.annotate(label.replace("-","−"),(i,y),xytext=(0,-3.3 if key=="b" else 3),
                    textcoords="offset points",ha="center",va="top" if key=="b" else "bottom",fontsize=7.6)
    ax.set_xlim(-.60,1.60)
    ax.set_xticks([0,1],functionals)
    ax.tick_params(axis="x",length=0,pad=3.1)
b.set(ylim=(-21.6,0),yticks=[-20,-15,-10,-5,0],ylabel=r"$I(0)/A$ (meV Å$^{-2}$)")
b.axhline(0,color="#677C83",lw=.65,clip_on=False)
c.set(ylim=(0,8.1),yticks=[0,2,4,6,8],ylabel=r"$\Delta I(-0.02\,\mathrm{Å})$ (meV/supercell)")

d.set(xlim=(-.108,.108),ylim=(-46,46),xticks=[-.1,-.05,0,.05,.1],
      xticklabels=["−0.10","−0.05","0","0.05","0.10"],yticks=[-40,-20,0,20,40],
      xlabel=r"$q$ (Å)",ylabel=r"$\Delta I$ (meV/supercell)")
d.axhline(0,color="#A9B5BB",lw=.55,zorder=0)
d.plot(qs,direct,color=GRAPHITE,lw=1,zorder=2)
d.plot([qs[0],qs[-1]],[-1000*force[0]*qs[0],-1000*force[0]*qs[-1]],
       color=GREEN,ls=DASH,lw=1.1,zorder=2.5)
d.plot(list(work),list(work.values()),marker="D",mfc="white",mec=PURPLE,mew=.9,ms=5.7,ls="none",zorder=3)
d.plot(qs,direct,marker="o",mec=GRAPHITE,mfc=GRAPHITE,mew=.45,ms=2.9,ls="none",zorder=4)
legend = [Line2D([],[],color=GRAPHITE,lw=1,marker="o",ms=2.8,label="Direct energy"),
          Line2D([],[],ls="none",marker="D",ms=4,mfc="white",mec=PURPLE,label="Force integral"),
          Line2D([],[],color=GREEN,ls=DASH,lw=1,label=r"$-f_{\rm int}(0)q$")]
d.legend(handles=legend,loc="lower left",bbox_to_anchor=(.01,.015),frameon=False,fontsize=6.1,
         handlelength=1.47,handletextpad=.4,borderaxespad=.10,labelspacing=.18)
save(fig,"Figure_4_spin_binding_and_displacement")

fig = plt.figure(figsize=(4.25,2.65))
ax = fig.add_axes([.155,.187,.812,.687])
ax.axhline(0,color="#A9B5BB",lw=.65,zorder=0)
ax.set(xlim=(-.107,.107),ylim=(-9,154),xticks=[-.1,-.05,0,.05,.1],
       xticklabels=["−0.10","−0.05","0","0.05","0.10"],yticks=[0,50,100,150],
       xlabel=r"Mode coordinate $q$ (Å)",ylabel=r"$\Delta E$ (meV per supercell)")
curves = [(une,RUST,DASH,"s","white",5.2,3,"Unencapsulated"),(enc,TEAL,"-","o",TEAL,3.8,4,"Encapsulated")]
for yy,co,style,marker,fill,ms,z,label in curves:
    ax.plot(qs,yy,color=co,ls=style,lw=1.15)
    ax.plot(qs,yy,ls="none",marker=marker,mfc=fill,mec=co,mew=.85,ms=ms,zorder=z)
handles = [Line2D([],[],color=co,ls=style,lw=1.15,marker=marker,mec=co,mfc=fill,mew=.85,
                  ms=4,label=label) for yy,co,style,marker,fill,ms,z,label in curves[::-1]]
ax.legend(handles=handles,ncol=2,loc="lower center",bbox_to_anchor=(.50,1.034),frameon=False,
          fontsize=7.7,handlelength=1.9,handletextpad=.45,columnspacing=1.35,borderaxespad=.15)
roi = (-.023,.023,-3.8,13.25)
edge = "#809397"
ax.add_patch(Rectangle((roi[0],roi[2]),roi[1]-roi[0],roi[3]-roi[2],
                       ec=edge,fc="#E9F1F2",lw=.6,zorder=.5))
ins = ax.inset_axes([.302,.48,.443,.45],zorder=5)
ins.set(xlim=roi[:2],ylim=roi[2:],facecolor="white",xticks=[-.02,0,.02],
        xticklabels=["−0.02","0","0.02"],yticks=[-3,0,5,10])
for spine in ins.spines.values():
    spine.set_visible(True)
    spine.set_color(edge)
    spine.set_linewidth(.6)
ins.tick_params(axis="both",labelsize=6.0,length=2,pad=1.4)
for tick in ins.get_xticklabels():
    tick.set_bbox(dict(facecolor="white",edgecolor="none",pad=.33))
ins.axhline(0,color="#B5C1C3",lw=.5,zorder=0)
ids=[i for i,q in enumerate(qs) if abs(q)<=.02]
for yy,co,style,marker,fill,ms,z,label in curves:
    ins.plot([qs[i] for i in ids],[yy[i] for i in ids],color=co,ls=style,lw=.82,marker=marker,
             mfc=fill,mec=co,mew=.68,ms=ms*.75,zorder=z)
for x,fraction in [(roi[0],0),(roi[1],1)]:
    ax.add_artist(ConnectionPatch((x,roi[3]),(fraction,0),ax.transData,ins.transAxes,
                                  color="#A9B9BB",lw=.55,zorder=.8,clip_on=False))
save(fig,"Figure_S7_deformation")
