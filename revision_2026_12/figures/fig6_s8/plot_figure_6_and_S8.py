"""Reproduce manuscript Fig. 6 and supplementary Fig. S8 (NumPy and Matplotlib 3.7+).

GC_reference_atom_heights.csv and GC_reference_cell.csv contain the surface-normal
coordinates and lattice vectors from GC_reference_29505380_0.in (array job 29505380_0).
The paired source table retains its original Figure_S8_source_data.csv filename.
"""
from pathlib import Path
import csv
import hashlib
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter


folder = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output-dir", type=Path, default=folder / "output",
                    help="Directory for generated PDF and PNG files (default: output beside the script).")
output = parser.parse_args().output_dir
output.mkdir(parents=True, exist_ok=True)
inputs = {
    "Figure_S8_source_data.csv": "b0af3b570ac8ae4aaa8bc746f604f2de52abfe4275ad3a0977ce8ab577196e19",
    "Table_S10_high_moment_forces_29795435.csv": "81089f66e3c67ef352a5fdcedf4ce140ff3d01161a5400b643f2a4c31be094ff",
    "planar_density_29795435.csv": "29961ad104126863684b1ef8cecb5a721899d1396b76472d8349fa8d93daa102",
    "GC_reference_atom_heights.csv": "771dcd567b2b10a59132a6fbae08511ad6d64092d95b8afe75c640d7a2650c15",
    "GC_reference_cell.csv": "819aa0f306ae9ff65fe2c7e64bb057e9bc5bbf9480c996f09a088e83b378de27",
}
for name, digest in inputs.items():
    if hashlib.sha256((folder / name).read_text(encoding="utf-8-sig").encode("utf-8")).hexdigest() != digest:
        raise ValueError(f"Unexpected input file: {name}")


def rows(name):
    with (folder / name).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


s8 = rows("Figure_S8_source_data.csv")
low = {(r["series"], r["group"]): float(r["value"]) for r in s8 if r["panel"] == "a"}
pdos = {(r["series"], r["group"]): float(r["value"]) for r in s8 if r["panel"] == "b"}
control = rows("Table_S10_high_moment_forces_29795435.csv")
assert len(low) == 9 and len(pdos) == 8 and len(control) == 6
assert all(int(r["atoms"]) == 16 for r in control)
high = {(r["support"], r["plane"]): float(r["mean_delta_Fz_eV_A"]) for r in control}
planes = ["Nb", "Se_top", "Se_bottom"]
for plane in planes:
    assert abs(low["D3", plane] + low["remainder", plane] - low["total", plane]) < 1e-12
    assert np.sign(high["with_sapphire", plane]) == np.sign(high["without_sapphire", plane])

atoms = rows("GC_reference_atom_heights.csv")
types = np.array([row["element"] for row in atoms])
heights = np.array([float(row["z_A"]) for row in atoms])
cell = np.array([[float(row[k]) for k in ("x_A", "y_A", "z_A")]
                 for row in rows("GC_reference_cell.csv")])
area = np.linalg.norm(np.cross(cell[0], cell[1]))
z, density = np.loadtxt(folder / "planar_density_29795435.csv", delimiter=",", skiprows=1).T
dz = np.diff(z)
assert len(z) == 576 and np.allclose(dz, dz[0]) and np.isfinite(density).all()
assert abs(len(z) * dz[0] - cell[2,2]) < .0001
integral = area * dz[0] * density.sum()
assert abs(integral + 1.5389480822565697e-5) < 1e-9
nb = heights[types == "Nb"].mean()
se = heights[types == "Se"]
sapphire = heights[np.isin(types, ["Al", "O"])]
layers = [("Lower Se",se[se<nb].mean()), ("Nb",nb), ("Upper Se",se[se>nb].mean()),
          ("hBN",heights[np.isin(types,["B","N"])].mean())]

ink, muted, rule, blue, burnt, green = "#233640", "#4E6069", "#91A1A7", "#176B82", "#B45430", "#497762"
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8.0, "pdf.fonttype": 42, "mathtext.fontset": "stixsans",
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .60,
    "axes.edgecolor": rule, "axes.labelcolor": ink, "text.color": ink,
    "xtick.color": muted, "ytick.color": muted, "xtick.labelsize": 7.4, "ytick.labelsize": 7.4,
    "xtick.major.size": 2.7, "ytick.major.size": 2.7, "xtick.major.width": .60, "ytick.major.width": .60,
})
fig = plt.figure(figsize=(6.4, 4.45))
a = fig.add_axes([.115, .563, .361, .284])
b = fig.add_axes([.610, .563, .361, .284])
c = fig.add_axes([.115, .106, .856, .266])
x = np.arange(3)
xt = ["Nb", "Upper Se", "Lower Se"]


def branch(letter, text, left, y):
    fig.text(left, y, letter, fontweight="bold", fontsize=10.8, va="baseline")
    fig.text(left+.044, y+.001, text, fontsize=8.5, va="baseline")


def legend(axis, handles, labels, ncol, **kwargs):
    return axis.legend(handles, labels, ncols=ncol, frameon=False, borderpad=0, borderaxespad=0,
                       handlelength=1.05, handletextpad=.4, columnspacing=.9, fontsize=7.1, **kwargs)


branch("a", "Low moment", .027, .961)
branch("b", "High moment", .523, .961)
branch("c", "High moment", .027, .431)
for axis in [a,b]:
    axis.axhline(0, color=rule, lw=.65, zorder=1)
    axis.set_xlim(-.58,2.58)
    axis.set_xticks(x,xt)
    axis.tick_params(axis="x",length=0,pad=3.5)
    axis.set_ylabel(r"Mean $\Delta F_z$  (eV Å$^{-1}$)", labelpad=3.5)
    def tick(v, pos):
        return "0" if abs(v)<1e-9 else f"{v:.2f}".replace("-", "−")
    axis.yaxis.set_major_formatter(FuncFormatter(tick))

# Pair the two additive contributions, with their resultant at the centre of each group.
a.bar(x-.150, [low["D3",p] for p in planes], width=.24, color=green, zorder=2)
a.bar(x+.150, [low["remainder",p] for p in planes], width=.24, color=burnt, zorder=2)
a.plot(x,[low["total",p] for p in planes], ls="none", marker="D", ms=4.3,
       mfc=ink, mec="white", mew=.45, zorder=3)
a.set(ylim=(-.16,.12), yticks=[-.15,-.10,-.05,0,.05,.10])
legend(a,[Patch(fc=green), Patch(fc=burnt), Line2D([],[],ls="none",marker="D",ms=3.9,color=ink)],
       ["D3(BJ)", "Remainder", "Total"],3,loc="lower left",bbox_to_anchor=(-.004,1.09))

b.bar(x-.16,[high["with_sapphire",p] for p in planes],width=.285,color=blue,zorder=2)
b.bar(x+.16,[high["without_sapphire",p] for p in planes],width=.285,color="#DEE9EB",edgecolor=blue,lw=.78,zorder=2)
b.set(ylim=(-.065,.086), yticks=[-.04,0,.04,.08])
legend(b,[Patch(fc=blue),Patch(fc="#DEE9EB",ec=blue,lw=.78)],["With sapphire","Without sapphire"],
       2,loc="lower left",bbox_to_anchor=(-.004,1.09))

scaled = density * 1e3
c.fill_between(z,0,scaled,where=scaled>=0,interpolate=True,color=blue,alpha=.79,lw=0)
c.fill_between(z,0,scaled,where=scaled<=0,interpolate=True,color=burnt,alpha=.76,lw=0)
c.axhline(0,color=rule,lw=.55,zorder=2)
c.plot(z,scaled,color=ink,lw=.77,zorder=3)
c.set(xlim=(8.75,28.25),ylim=(-.735,.765),xticks=np.arange(10,29,2),yticks=[-.6,-.3,0,.3,.6])
c.yaxis.set_major_formatter(FuncFormatter(lambda v,_: "0" if abs(v)<1e-9 else f"{v:.1f}".replace("-","−")))
c.set_xlabel(r"Height along the surface normal, $z$ (Å)", labelpad=3.5)
c.set_ylabel(r"$\Delta\bar{n}(z)$  ($10^{-3}$ e Å$^{-3}$)",labelpad=3.5)
for label,pos in layers:
    c.axvline(pos,ymin=.03,ymax=.91,color="#A6B4B9",ls=(0,(2.1,2.8)),lw=.57,zorder=0)
    c.text(pos,.955,label,transform=c.get_xaxis_transform(),va="bottom",ha="center",fontsize=7.2)
c.plot([sapphire.min(),sapphire.max()],[.914,.914],transform=c.get_xaxis_transform(),
       color=rule,lw=.6,marker="|",ms=3.3,mew=.6)
c.text((sapphire.min()+sapphire.max())/2,.955,"Sapphire",transform=c.get_xaxis_transform(),
       ha="center",va="bottom",fontsize=7.2)
legend(c,[Patch(fc=blue,alpha=.79),Patch(fc=burnt,alpha=.76)],
       ["Electron accumulation","Electron depletion"],2,loc="lower right",
       bbox_to_anchor=(.971,.427),bbox_transform=fig.transFigure)


def save(figure, name, title):
    figure.savefig(output/(name+".pdf"),metadata={"Title":title})
    figure.savefig(output/(name+".png"),dpi=450,facecolor="white")
    plt.close(figure)


save(fig,"Figure_6_mechanism","Forces and electron redistribution in hBN-encapsulated NbSe2")

orbfig = plt.figure(figsize=(4.45,2.35))
ax = orbfig.add_axes([.17,.215,.796,.587])
groups = ["Nb_dxy_dx2y2_sum","Nb_dz2_sum","Se_top_p_sum","Se_bottom_p_sum"]
labels = [r"Nb $d_{xy},d_{x^2-y^2}$",r"Nb $d_{z^2}$",r"Upper Se $p$",r"Lower Se $p$"]
xo = np.arange(len(groups))
ax.bar(xo-.16,[pdos["encapsulated",g] for g in groups],width=.285,color=blue)
ax.bar(xo+.16,[pdos["unencapsulated",g] for g in groups],width=.285,color=burnt)
ax.set(xlim=(-.50,3.50),ylim=(0,2.10),yticks=np.arange(0,2.01,.5),xticks=xo,xticklabels=labels)
ax.tick_params(axis="x",length=0,pad=4)
ax.set_ylabel("PDOS at $E_F$\n"+r"(states eV$^{-1}$ supercell$^{-1}$)",labelpad=5)
legend(ax,[Patch(fc=blue),Patch(fc=burnt)],["Encapsulated","Unencapsulated"],2,
       loc="lower center",bbox_to_anchor=(.50,1.13))
save(orbfig,"Figure_S8_orbital_weight","Orbital character at each stack's Fermi level")
print(f"Checked {len(z)} density points, integral {integral:.8e} electrons, 3 force decompositions, 6 control means and 8 orbital values")
