"""Figures of the paper on crack closure in heated dry-stacked BCEPQ prisms (Fire Technology draft).

Draws five figures, and writes the values each one shows as a CSV beside it, from the states that
prism_fields.py keeps (one .npz per run):

    fig_prism_mesh            exterior face of the prism and the mesh in plan
    fig_heating_fields        temperature and crack damage at the end of heating, 600/800/1000 °C
    fig_damage_evolution_600C load-displacement at 600 °C and maps of damage and joint contact at four stages
    fig_load_closure_damage   load, joint closure and damaged ceramic against displacement, 30-1000 °C,
                              and model peaks against the test peaks
    fig_crack_closure         600 and 800 °C with and without crack closure

    python examples/fire_technology/prism_fields.py                                  # about 35 min
    python examples/fire_technology/prism_fields.py --temperatures 600 800 --no-closure
    python examples/fire_technology/figures.py

Figure width is 174 mm (Springer two-column width); PNG at 400 dpi.
"""
import argparse
import csv
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import ListedColormap
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Rectangle
from matplotlib.tri import Triangulation

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
from mef_masonry import mesh as msh
from mef_masonry.parameters import Geometry, LOADS_UFV_KGF
from mef_masonry.thermal import Materials

ap = argparse.ArgumentParser()
ap.add_argument("--states", default=os.path.join(ROOT, "results", "fire_technology", "states"))
ap.add_argument("--out", default=os.path.join(ROOT, "results", "fire_technology", "figures"))
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "legend.frameon": False, "xtick.direction": "out", "ytick.direction": "out",
    "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
})
GREY = "#6B6B6B"


def panel_letter(ax, letter, dx=-0.18, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="left", va="bottom")


def write_csv(name, header, rows):
    with open(os.path.join(a.out, name + ".csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in rows:
            w.writerow(["" if (isinstance(v, float) and not np.isfinite(v)) else
                        (f"{v:.5g}" if isinstance(v, (float, np.floating)) else v) for v in r])


# ---------------------------------------------------------------- states and mesh
RUNS = ["30C", "600C", "800C", "1000C", "600C_no_closure", "800C_no_closure"]
S = {}
for k in RUNS:
    p = os.path.join(a.states, f"prism_{k}.npz")
    if not os.path.exists(p):
        sys.exit(f"missing {p}: run prism_fields.py first (see the docstring)")
    S[k] = np.load(p)

geo = Geometry()
M = Materials()
m = msh.prism_mesh(geo, h=0.012, dz=0.020, t_joint=M.joint.thickness)   # the mesh of prism_fields.py
if not np.allclose(m.xyz, S["600C"]["xyz"], atol=1e-6):
    sys.exit("the mesh differs from the one of the stored runs")
cen = m.xyz[m.conn3].mean(1)
xy, T2 = m.m2d.xy, m.m2d.tri
L_MM = 1e3 * m.xyz[:, 0].max()
W = 2 * xy[:, 1].max()                       # half model: y from the exterior face to the symmetry plane
W_MM = 1e3 * W
HX = np.array(geo.hole_centres)
R_HOLE = geo.hole_diameter / 2
tri_full = Triangulation(np.r_[xy[:, 0], xy[:, 0]] * 1e3, np.r_[xy[:, 1], W - xy[:, 1]] * 1e3,
                         np.r_[T2, T2 + len(xy)])          # the half model and its mirror image
lay6 = m.layers[6]                                          # the central unit (course 2)
Z_MID = (lay6.z0 + (lay6.z1 - lay6.z0) / 3, lay6.z0 + 2 * (lay6.z1 - lay6.z0) / 3)
Z_JOINT = (m.layers[7].z0 - 1e-4, m.layers[7].z1 + 1e-4)   # bed joint above it


def ce_glob(z):
    return z["id_glob"][z["ic"]]


def j_glob(z):
    return z["id_glob"][z["ij"]]


def layer_sel(gids, z0, z1):
    zc = cen[gids, 2]
    return (zc > z0) & (zc < z1)


def per_triangle(gids, vals):
    v = np.full(len(T2), np.nan)
    v[m.tri_of[gids]] = vals
    return np.r_[v, v]


def plan(ax, v, cmap, vmin, vmax):
    mask = ~np.isfinite(v)
    tri_full.set_mask(mask)
    pc = ax.tripcolor(tri_full, facecolors=np.where(mask, 0, v), cmap=cmap, vmin=vmin, vmax=vmax, edgecolors="none")
    tri_full.set_mask(None)
    for x in HX:
        ax.add_patch(Circle((x * 1e3, W_MM / 2), R_HOLE * 1e3, fill=False, lw=0.5, ec=GREY))
    ax.add_patch(Rectangle((0, 0), L_MM, W_MM, fill=False, lw=0.5, ec=GREY))
    ax.set_xlim(-4, L_MM + 4); ax.set_ylim(-4, W_MM + 4); ax.set_aspect("equal"); ax.axis("off")
    return pc


def series(z):
    """load, closed bed-joint area and damaged ceramic at the end of heating and at every load increment"""
    ph = z["phase"]
    ih = np.nonzero(ph == "heating")[0]
    il = np.nonzero(ph == "load")[0]
    inc = np.r_[ih[-1], il] if len(ih) else il
    disp = np.r_[0.0, z["label"][il] * 1e3] if len(ih) else z["label"][il] * 1e3
    vol = z["vol_ceramic"].astype(float)
    return dict(
        increment=inc, displacement_mm=disp, load_kN=z["load_N"][inc] / 1e3,
        bed_joint_area_closed_frac=z["contact_fraction"][inc],     # closed share of the bed-joint area (Step.contact)
        ceramic_d_gt_half_vol_frac=np.array([(vol * (z["d"][i].astype(float) > 0.5)).sum() / vol.sum() for i in inc]),
        ceramic_dt_gt_half_vol_frac=np.array([(vol * (z["dt"][i].astype(float) > 0.5)).sum() / vol.sum() for i in inc]),
        converged=z["converged"][inc].astype(bool))


SER = {k: series(S[k]) for k in RUNS}
P_TEST = {T: LOADS_UFV_KGF[T] * 9.80665 / 1e3 for T in (30, 600, 800, 1000)}
CT = {"30C": ("#4D4D4D", "30 °C"), "600C": ("#5B2A86", "600 °C"), "800C": ("#A23B2A", "800 °C"), "1000C": ("#C25E00", "1000 °C")}
LS = {"30C": ":", "600C": "-", "800C": "--", "1000C": "-."}
CM_D = plt.get_cmap("Purples")
CM_T = plt.get_cmap("inferno")
CM_C = ListedColormap(["#F2F2F2", "#4D4D4D"])
SER_KEYS = ["increment", "displacement_mm", "load_kN", "bed_joint_area_closed_frac", "ceramic_d_gt_half_vol_frac",
            "ceramic_dt_gt_half_vol_frac", "converged"]

# ---------------------------------------------------------------- prism and mesh
z0 = S["600C"]
mat = z0["mat"]
MAT = {1: ("ceramic unit", "#D8A48F", "#B5806C"), 2: ("dry joint", "#2B2B2B", "#2B2B2B"),
       3: ("capping", "#E9D8A6", "#C9B57F"), 4: ("steel plate", "#8C8C8C", "#6E6E6E")}
NAME = {0: "air (hole)", 1: "ceramic", 2: "dry joint", 3: "capping", 4: "steel plate"}
X = m.xyz[m.conn3]
onf = np.abs(X[:, :, 1]) < 1e-9
face = np.nonzero(onf.sum(1) == 4)[0]                       # element faces on the exterior face y = 0
rects, rows1 = [], []
for e in face:
    p = X[e][onf[e]] * 1e3
    x0, x1, zz0, zz1 = p[:, 0].min(), p[:, 0].max(), p[:, 2].min(), p[:, 2].max()
    rects.append([(x0, zz0), (x1, zz0), (x1, zz1), (x0, zz1)])
    rows1.append(["a", int(e), "", int(mat[e]), NAME[int(mat[e])], x0, x1, zz0, zz1] + [np.nan] * 6)
e6 = np.nonzero(z0["layer"] == 6)[0]
e6 = e6[np.isclose(cen[e6, 2], cen[e6, 2].min())]           # first layer of the central unit
tri_mat = np.zeros(len(T2), int)
tri_mat[m.tri_of[e6]] = mat[e6]
for t, (tr, mt) in enumerate(zip(xy[T2] * 1e3, tri_mat)):
    rows1.append(["b", "", t, int(mt), NAME[int(mt)]] + [np.nan] * 4 + list(tr.ravel()))
write_csv("fig_prism_mesh", ["panel", "element", "triangle", "material", "material_name", "x_min_mm", "x_max_mm",
                             "z_min_mm", "z_max_mm", "x1_mm", "y1_mm", "x2_mm", "y2_mm", "x3_mm", "y3_mm"], rows1)

fig = plt.figure(figsize=(6.6, 2.75))
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.3], height_ratios=[1, 0.55], left=0.07, right=0.99,
              top=0.9, bottom=0.03, wspace=0.10, hspace=0.18)
ax = fig.add_subplot(gs[:, 0])
ax.add_collection(PolyCollection(rects, facecolors=[MAT[int(mat[e])][1] for e in face],
                                 edgecolors=[MAT[int(mat[e])][2] for e in face], linewidths=0.3))
ax.set_xlim(-45, 435); ax.set_ylim(-48, 385); ax.set_aspect("equal"); ax.axis("off")
ax.annotate("", xy=(210, 328), xytext=(210, 382), arrowprops=dict(arrowstyle="-|>", color="black", lw=1.0))
ax.text(222, 362, "platen displacement", fontsize=7, va="center")
ax.annotate("", xy=(0, -36), xytext=(L_MM, -36), arrowprops=dict(arrowstyle="<->", color=GREY, lw=0.7))
ax.text(L_MM / 2, -42, f"{L_MM:.0f} mm", ha="center", va="top", fontsize=7, color=GREY)
ax.annotate("", xy=(-14, 0), xytext=(-14, 300), arrowprops=dict(arrowstyle="<->", color=GREY, lw=0.7))
ax.text(-21, 150, "300 mm, 5 courses", ha="right", va="center", rotation=90, fontsize=7, color=GREY)
ax.set_title("Prism, exterior face", loc="left", fontsize=8, pad=2)
panel_letter(ax, "a", dx=-0.10, dy=1.0)
ax2 = fig.add_subplot(gs[0, 1])
xyf = np.c_[tri_full.x, tri_full.y]
polys = xyf[tri_full.triangles]
tf = np.r_[tri_mat, tri_mat]
keep = tf != 0
nh = keep[:len(T2)].sum()
ax2.add_collection(PolyCollection(polys[keep][:nh], facecolors=[MAT[c][1] for c in tf[keep][:nh]],
                                  edgecolors=[MAT[c][2] for c in tf[keep][:nh]], linewidths=0.3))
ax2.add_collection(PolyCollection(polys[keep][nh:], facecolors=[MAT[c][1] for c in tf[keep][nh:]],
                                  edgecolors="none", alpha=0.45))
for hx in HX * 1e3:
    ax2.add_patch(Circle((hx, W_MM / 2), R_HOLE * 1e3, fill=False, ec=GREY, lw=0.6))
ax2.plot([0, L_MM], [W_MM / 2, W_MM / 2], ls=(0, (4, 2, 1, 2)), color=GREY, lw=0.7)
ax2.text(L_MM + 6, 70, "symmetry plane", fontsize=7, va="center", color=GREY)
ax2.text(L_MM + 6, 30, "modelled half", fontsize=7, va="center")
ax2.text(L_MM + 6, 110, "mirror", fontsize=7, va="center", color=GREY)
ax2.text(140, 126, f"holes Ø{geo.hole_diameter * 1e3:.0f} mm", ha="center", va="center", fontsize=7, color="#4D4D4D")
ax2.annotate("", xy=(-8, 0), xytext=(-8, W_MM), arrowprops=dict(arrowstyle="<->", color=GREY, lw=0.7))
ax2.text(-14, W_MM / 2, f"{W_MM:.0f} mm", ha="right", va="center", rotation=90, fontsize=7, color=GREY)
ax2.set_xlim(-30, 525); ax2.set_ylim(-3, 143); ax2.set_aspect("equal"); ax2.axis("off")
ax2.set_title("Mesh in plan, central course", loc="left", fontsize=8, pad=2)
panel_letter(ax2, "b", dx=-0.08, dy=1.0)
lax = fig.add_subplot(gs[1, 1]); lax.axis("off")
lax.legend(handles=[Patch(fc=MAT[c][1], ec=MAT[c][2], lw=0.5, label=MAT[c][0]) for c in (1, 2, 3, 4)],
           loc="upper left", bbox_to_anchor=(0.05, 1.0), ncol=4, fontsize=7, handlelength=1.0, borderaxespad=0,
           columnspacing=1.0)
lax.text(0.05, 0.42, f"{len(m.xyz):,} nodes and {len(m.conn3):,} six-node wedge elements in the half model;\n"
                     "12 mm triangles in plan, each unit in 3 layers, 2 mm dry bed joints",
         transform=lax.transAxes, fontsize=7, va="top")
fig.savefig(os.path.join(a.out, "fig_prism_mesh.png")); plt.close(fig)

# ---------------------------------------------------------------- fields at the end of heating
fig = plt.figure(figsize=(6.62, 2.35))
g2 = GridSpec(2, 4, figure=fig, width_ratios=[1, 1, 1, 0.045], left=0.125, right=0.915, top=0.86, bottom=0.03,
              hspace=0.36, wspace=0.05)
rows2 = []
for k, key in enumerate(["600C", "800C", "1000C"]):
    z = S[key]
    g = ce_glob(z)
    s = layer_sel(g, *Z_MID)
    ih = np.nonzero(z["phase"] == "heating")[0][-1]
    Tel = z["T_heating"][-1][m.conn3[g]].mean(1)
    dth = z["dt"][ih].astype(float)
    ax = fig.add_subplot(g2[0, k]); pcT = plan(ax, per_triangle(g[s], Tel[s]), CM_T, 350, 1000)
    ax.set_title(f"{key[:-1]} °C test", loc="left", fontsize=8, pad=3)
    if k == 0:
        ax.text(-0.05, 0.5, "temperature", transform=ax.transAxes, ha="right", va="center", fontsize=8)
        panel_letter(ax, "a", dx=-0.25, dy=1.15)
    ax = fig.add_subplot(g2[1, k]); pcD = plan(ax, per_triangle(g[s], dth[s]), CM_D, 0, 1)
    if k == 0:
        ax.text(-0.05, 0.5, "crack\ndamage $d_t$", transform=ax.transAxes, ha="right", va="center", fontsize=8)
        panel_letter(ax, "b", dx=-0.25, dy=1.15)
    for pan, q, vals in (("a", "temperature_C", Tel[s]), ("b", "crack_damage_dt", dth[s])):
        rows2 += [[pan, key, int(ih), 0.0, int(e), cen[e, 0] * 1e3, cen[e, 1] * 1e3, q, float(v)] for e, v in zip(g[s], vals)]
cb = fig.colorbar(pcT, cax=fig.add_subplot(g2[0, 3]), ticks=[400, 600, 800, 1000])
cb.ax.tick_params(labelsize=7); cb.set_label("°C", fontsize=7)
cb = fig.colorbar(pcD, cax=fig.add_subplot(g2[1, 3]), ticks=[0, 0.5, 1]); cb.ax.tick_params(labelsize=7)
fig.suptitle("Before any load: temperature and cracking at mid-height of the central unit", x=0.125, ha="left",
             y=0.995, fontsize=9)
fig.savefig(os.path.join(a.out, "fig_heating_fields.png")); plt.close(fig)
write_csv("fig_heating_fields", ["panel", "case", "increment", "displacement_mm", "element", "x_mm", "y_mm",
                                 "quantity", "value"], rows2)

# ---------------------------------------------------------------- damage evolution at 600 °C
z = S["600C"]
Pz = z["load_N"] / 1e3
ph = z["phase"]
ih = np.nonzero(ph == "heating")[0][-1]
il = np.nonzero(ph == "load")[0]
dl = z["label"] * 1e3
ipk = il[np.argmax(Pz[il])]
pre = il[il < ipk]
i50 = pre[np.argmin(np.abs(Pz[pre] - Pz[ipk] / 2))]         # load increment nearest half the peak before it
stages = [ih, i50, ipk, il[-1]]
gid, ij_g = ce_glob(z), j_glob(z)
sec = layer_sel(gid, *Z_MID)
jsel = z["bed"] & layer_sel(ij_g, *Z_JOINT)
rows3 = [["a", "600C", "", int(i), 0.0 if i == ih else dl[i], "", np.nan, np.nan, "load_kN", Pz[i]] for i in np.r_[ih, il]]
fig = plt.figure(figsize=(6.85, 4.55))
gt = GridSpec(1, 5, figure=fig, width_ratios=[1, 1, 1, 1, 0.045], left=0.115, right=0.925, top=0.955, bottom=0.66,
              wspace=0.05)
gm = GridSpec(3, 5, figure=fig, width_ratios=[1, 1, 1, 1, 0.045], left=0.115, right=0.925, top=0.53, bottom=0.03,
              hspace=0.38, wspace=0.05)
ax0 = fig.add_subplot(gt[0, :4])
ax0.plot(np.r_[0, dl[il]], np.r_[Pz[ih], Pz[il]], color="#3B2C7A", lw=1.4, marker="o", ms=2.0)
ax0.axhline(P_TEST[600], color=GREY, lw=0.8, ls="--")
ax0.text(0.82, P_TEST[600] + 2.5, f"test peak, {P_TEST[600]:.1f} kN", color=GREY, fontsize=7, ha="right", va="bottom")
lab_off = {0: (0.035, 6), 1: (-0.045, 6), 2: (0, 9), 3: (0.035, 5)}
for k, i in enumerate(stages):
    xs = 0 if i == ih else dl[i]
    ax0.plot(xs, Pz[i], "o", ms=4.5, mfc="white", mec="black", mew=0.8, zorder=5)
    ax0.text(xs + lab_off[k][0], Pz[i] + lab_off[k][1], str(k + 1), ha="center", va="bottom", fontsize=8,
             fontweight="bold", zorder=6)
ax0.set_xlabel("platen displacement after heating (mm)"); ax0.set_ylabel("load (kN)")
ax0.set_xlim(-0.06, 0.84); ax0.set_ylim(0, 115)
ax0.set_title("Prism heated to 600 °C, then loaded: model and test peak", loc="left")
panel_letter(ax0, "a", dx=-0.075)
rows = [("crack\ndamage $d_t$", "dt", "crack_damage_dt"), ("effective\ndamage $d$", "d", "effective_damage_d"),
        ("bed joint\ncontact", "contact", "bed_joint_closed")]
heads = ["1  after heating", "2  half the peak", "3  peak", "4  after the peak"]
for r, (lab, key, qname) in enumerate(rows):
    for k, i in enumerate(stages):
        xs = 0.0 if i == ih else dl[i]
        ax = fig.add_subplot(gm[r, k])
        if key == "contact":
            cont = np.unpackbits(z["joint_contact"][i])[:len(ij_g)].astype(float)
            pc = plan(ax, per_triangle(ij_g[jsel], cont[jsel]), CM_C, 0, 1)
            vals, ee = cont[jsel], ij_g[jsel]
        else:
            vals, ee = z[key][i].astype(float)[sec], gid[sec]
            pc = plan(ax, per_triangle(ee, vals), CM_D, 0, 1)
        rows3 += [["b", "600C", k + 1, int(i), xs, int(e), cen[e, 0] * 1e3, cen[e, 1] * 1e3, qname, float(v)]
                  for e, v in zip(ee, vals)]
        if r == 0:
            ax.set_title(heads[k], loc="left", fontsize=8, pad=3)
        if k == 0:
            ax.text(-0.05, 0.5, lab, transform=ax.transAxes, ha="right", va="center", fontsize=8)
            if r == 0:
                panel_letter(ax, "b", dx=-0.33, dy=1.15)
    if key == "dt":
        cb = fig.colorbar(pc, cax=fig.add_subplot(gm[0:2, 4]), ticks=[0, 0.5, 1])
        cb.ax.tick_params(labelsize=7); cb.set_label("damage", fontsize=7)
    if key == "contact":
        lax = fig.add_subplot(gm[2, 4]); lax.axis("off")
        lax.legend(handles=[Patch(fc="#4D4D4D", label="closed"), Patch(fc="#F2F2F2", ec=GREY, lw=0.4, label="open")],
                   loc="center left", bbox_to_anchor=(-0.6, 0.5), fontsize=7, handlelength=0.9, borderaxespad=0)
fig.savefig(os.path.join(a.out, "fig_damage_evolution_600C.png")); plt.close(fig)
write_csv("fig_damage_evolution_600C", ["panel", "case", "stage", "increment", "displacement_mm", "element", "x_mm",
                                        "y_mm", "quantity", "value"], rows3)

# ---------------------------------------------------------------- load, joint closure and damage, 30-1000 °C
keys4 = ["30C", "600C", "800C", "1000C"]
pm = [SER[k]["load_kN"].max() for k in keys4]
pt = [P_TEST[int(k[:-1])] for k in keys4]
fig = plt.figure(figsize=(6.6, 4.7))
gt = GridSpec(1, 2, figure=fig, width_ratios=[1.5, 1], left=0.09, right=0.98, top=0.94, bottom=0.6, wspace=0.3)
gb = GridSpec(1, 2, figure=fig, left=0.09, right=0.98, top=0.42, bottom=0.09, wspace=0.3)
ax_a, ax_b, ax_c, ax_d = fig.add_subplot(gt[0]), fig.add_subplot(gt[1]), fig.add_subplot(gb[0]), fig.add_subplot(gb[1])
for k in keys4:
    s, col = SER[k], CT[k][0]
    ax_a.plot(s["displacement_mm"], s["load_kN"], color=col, lw=1.3, ls=LS[k])
    nc = ~s["converged"]
    ax_a.plot(s["displacement_mm"][nc], s["load_kN"][nc], ls="none", marker="o", ms=3.5, mfc="white", mec=col, mew=0.8)
    ax_c.plot(s["displacement_mm"], 100 * s["bed_joint_area_closed_frac"], color=col, lw=1.3, ls=LS[k])
    ax_d.plot(s["displacement_mm"], 100 * s["ceramic_d_gt_half_vol_frac"], color=col, lw=1.3, ls=LS[k])
hand = [Line2D([], [], color=CT[k][0], ls=LS[k], lw=1.3, label=CT[k][1]) for k in keys4]
hand.append(Line2D([], [], ls="none", marker="o", ms=3.5, mfc="white", mec="#4D4D4D", label="not converged\n(60 iterations)"))
ax_a.legend(handles=hand, loc="lower right", fontsize=7, handlelength=2.2, borderaxespad=0.2)
ax_a.set_xlabel("platen displacement after heating (mm)"); ax_a.set_ylabel("load (kN)")
ax_a.set_xlim(0, 0.8); ax_a.set_ylim(0, 112)
ax_a.set_title("Peak load nearly unchanged by heating", loc="left"); panel_letter(ax_a, "a", dx=-0.12)
x = np.arange(4)
ax_b.plot(x, pt, ls="none", marker="s", ms=6, mfc="white", mec="black", mew=0.9, label="test")
ax_b.plot(x, pm, ls="none", marker="o", ms=5, color="#5B2A86", label="model")
ax_b.annotate(f"{100 * (pm[3] / pt[3] - 1):.0f}%", xy=(3, pm[3]), xytext=(2.35, pm[3] - 7), fontsize=7, color="#5B2A86",
              arrowprops=dict(arrowstyle="-", color="#5B2A86", lw=0.6))
ax_b.set_xticks(x, ["30", "600", "800", "1000"]); ax_b.set_xlabel("test temperature (°C)"); ax_b.set_ylabel("peak load (kN)")
ax_b.set_xlim(-0.5, 3.5); ax_b.set_ylim(85, 120); ax_b.legend(loc="upper left", fontsize=7, handletextpad=0.2)
ax_b.set_title("Within 2% up to 800 °C", loc="left"); panel_letter(ax_b, "b", dx=-0.3)
for ax_, lab, ttl, lt, yl in [(ax_c, "bed-joint area closed (%)", "Joints close before the peak", "c", 100),
                              (ax_d, "ceramic with $d$ > 0.5 (%)", "Cracks close, then crushing spreads", "d", 60)]:
    ax_.set_xlabel("platen displacement after heating (mm)"); ax_.set_ylabel(lab); ax_.set_xlim(0, 0.8); ax_.set_ylim(0, yl)
    ax_.set_title(ttl, loc="left"); panel_letter(ax_, lt, dx=-0.2)
fig.savefig(os.path.join(a.out, "fig_load_closure_damage.png")); plt.close(fig)
rows4 = []
for k, p_m, p_t in zip(keys4, pm, pt):
    s = SER[k]
    d_pk = s["displacement_mm"][np.argmax(s["load_kN"])]
    rows4 += [[k] + [s[c][i].item() for c in SER_KEYS] + [p_m, p_t, d_pk] for i in range(len(s["increment"]))]
write_csv("fig_load_closure_damage", ["case"] + SER_KEYS + ["model_peak_kN", "test_peak_kN", "model_peak_displacement_mm"], rows4)

# ---------------------------------------------------------------- with and without crack closure
pairs = [("600C", "600C_no_closure"), ("800C", "800C_no_closure")]
fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(6.6, 2.55), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.3,
                                                                              left=0.09, right=0.98, top=0.88, bottom=0.17))
rows5 = []
for w, wo in pairs:
    col = CT[w][0]
    for key, ls in [(w, "-"), (wo, (0, (4, 2)))]:
        s = SER[key]
        nc = ~s["converged"]
        ax_a.plot(s["displacement_mm"], s["load_kN"], color=col, ls=ls, lw=1.3)
        ax_a.plot(s["displacement_mm"][nc], s["load_kN"][nc], ls="none", marker="o", ms=3.5, mfc="white", mec=col, mew=0.8)
        ax_b.plot(s["displacement_mm"], 100 * s["ceramic_d_gt_half_vol_frac"], color=col, ls=ls, lw=1.3)
        T = int(key.split("C")[0])
        rows5 += [[key] + [s[c][i].item() for c in SER_KEYS] + ["no_closure" not in key, T, P_TEST[T]]
                  for i in range(len(s["increment"]))]
ax_a.axhspan(min(P_TEST[600], P_TEST[800]), max(P_TEST[600], P_TEST[800]), color="#BDBDBD", lw=0, zorder=0)
ax_a.text(0.02, 101, f"test peaks, {P_TEST[600]:.1f}-{P_TEST[800]:.1f} kN", fontsize=7, color="#4D4D4D", va="bottom")
pk6, pk8 = SER["600C_no_closure"]["load_kN"].max(), SER["800C_no_closure"]["load_kN"].max()
ax_a.text(0.475, 70, "peaks without closure", fontsize=7, color="#4D4D4D", va="bottom")
ax_a.text(0.475, 63, f"600 °C: {pk6:.1f} kN ({100 * (pk6 / SER['600C']['load_kN'].max() - 1):.0f}%)", fontsize=7,
          color=CT["600C"][0], va="bottom")
ax_a.text(0.475, 56, f"800 °C: {pk8:.1f} kN ({100 * (pk8 / SER['800C']['load_kN'].max() - 1):.0f}%)", fontsize=7,
          color=CT["800C"][0], va="bottom")
hand = [Line2D([], [], color=CT["600C"][0], lw=1.3, label="600 °C"), Line2D([], [], color=CT["800C"][0], lw=1.3, label="800 °C"),
        Line2D([], [], color="#4D4D4D", lw=1.3, label="with crack closure"),
        Line2D([], [], color="#4D4D4D", lw=1.3, ls=(0, (4, 2)), label="without")]
ax_a.legend(handles=hand, loc="lower right", fontsize=7, handlelength=2.2, borderaxespad=0.2)
ax_a.set_xlabel("platen displacement after heating (mm)"); ax_a.set_ylabel("load (kN)"); ax_a.set_xlim(0, 0.7); ax_a.set_ylim(0, 112)
ax_a.set_title("Without crack closure the peak falls by a third", loc="left"); panel_letter(ax_a, "a", dx=-0.12)
ax_b.set_xlabel("platen displacement after heating (mm)"); ax_b.set_ylabel("ceramic with $d$ > 0.5 (%)")
ax_b.set_xlim(0, 0.7); ax_b.set_ylim(0, 60)
ax_b.set_title("Without closure, damage persists", loc="left"); panel_letter(ax_b, "b", dx=-0.2)
fig.savefig(os.path.join(a.out, "fig_crack_closure.png")); plt.close(fig)
write_csv("fig_crack_closure", ["case"] + SER_KEYS + ["crack_closure", "temperature_C", "test_peak_kN"], rows5)

for k in RUNS:
    s = SER[k]
    i = int(np.argmax(s["load_kN"]))
    print(f"{k:16s} peak {s['load_kN'][i]:6.2f} kN at {s['displacement_mm'][i]:.3f} mm; bed-joint area closed at the peak "
          f"{100 * s['bed_joint_area_closed_frac'][i]:.0f}%; ceramic with d > 0.5 at the start {100 * s['ceramic_d_gt_half_vol_frac'][0]:.1f}%, "
          f"at the peak {100 * s['ceramic_d_gt_half_vol_frac'][i]:.1f}%; {int((~s['converged']).sum())} increments not converged")
print("Figures and CSV files in", a.out)
