"""解説資料 explain_sec3_4.md の図 A。既存の crm_edfid_all.tsv の値を並べるだけ(L=16、U=12、開放端鎖、中央のサイト)。"""
from pathlib import Path
import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
H = Path(__file__).resolve().parent
plt.rcParams.update({"font.family": ["Hiragino Sans"], "font.size": 9, "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False})
d = pd.read_csv(H.parents[1] / "crm_edfid_all.tsv", sep="\t")
q = d[(d.W == 1) & (d.LX == 16) & (d.geometry == "cylinder") & (d.U == 12) & (d.prior == "UHF")].set_index("observable")
v = lambda o, c: float(q.loc[o, c])
SS = v("SzSz nb", "prior_val") + 2 * v("SxSx nb", "prior_val")
charge = v("ZZ up-up nb", "prior_val") - 4 * v("SzSz nb", "prior_val")
rows = [("オンサイト $Z_\\uparrow Z_\\downarrow$(電荷)", v("ZZ onsite", "true"), v("ZZ onsite", "prior_val"), v("ZZ onsite", "prior_val")),
        ("隣接 $Z_\\uparrow Z_\\uparrow$(スピン)", v("ZZ up-up nb", "true"), v("ZZ up-up nb", "prior_val"), charge + 4 / 3 * SS),  # 式(2.20)
        ("単一サイト $Z_\\uparrow$", 0.0, -2 * abs(v("Sz", "prior_val")), 0.0)]
fig, ax = plt.subplots(figsize=(6.6, 2.5), constrained_layout=True)
for k, (n, x, u, s) in enumerate(rows):
    y = 2 - k
    ax.plot([x, u], [y, y], color="#c9c8c3", lw=2, zorder=1)
    for val, dy, c, m, lab in ((x, 0, "#2a78d6", "o", "真の値"), (u, 0, "#eb6834", "s", "UHF"), (s, -.28, "#1baf7a", "^", "UHF-sym")):
        ax.scatter(val, y + dy, s=52, color=c, marker=m, edgecolors="white", linewidths=1, zorder=3, label=lab if k == 0 else None)
ax.set_yticks([2, 1, 0], [r[0] for r in rows]); ax.tick_params(axis="y", length=0)
ax.set_xlim(-1.05, .1); ax.set_ylim(-.5, 2.4); ax.set_xlabel("期待値"); ax.grid(axis="x", color="#e4e3df", lw=.6); ax.set_axisbelow(True)
fig.legend(loc="outside upper center", ncol=3, frameon=False)
fig.savefig(H / "explain34_values.png", dpi=250)
