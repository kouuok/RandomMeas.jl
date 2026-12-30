"""修論 3 章の本文に書く 1 次元 56 系の数値を、既存の crm_edfid_all.tsv だけから求める(新しい数値計算はしない)。
比較のため、変更前の 80 系の値も並べて出す。"""
import numpy as np, pandas as pd
D = pd.read_csv("crm_edfid_all.tsv", sep="\t"); D = D[D.exact == "yes"]
KEY = ["W", "LX", "geometry", "U"]
for name, d in (("80 系", D), ("1 次元 56 系", D[D.dim == "1D"])):
    d = d.copy(); d["a"] = d.Delta.abs()
    u = d.prior == "UHF"
    on, nb = d.observable == "ZZ onsite", d.observable == "ZZ up-up nb"
    bi = d.bipartite.astype(str) == "true"
    if d.bipartite.dtype == bool: bi = d.bipartite
    print(f"==== {name}: 系の数 {d.groupby(KEY).ngroups}、格子 {d.groupby(KEY[:3]).ngroups}、Hvar 最大 {d.Hvar.abs().max():.1e}")
    print(" 切断 MPS の種類", sorted({p for p in d.prior if p != 'UHF'}, key=lambda s: int(s[3:]) if s[3:].isdigit() else 0))
    t = d[on & ~u & bi & (d.D_supp > 0)]; r = t.a / (2*t.D_supp)
    print(f" 切断 MPS オンサイト(二部格子)全 {len(d[on&~u&bi])} 点")
    for c in (0, 1e-9, 1e-7, 1e-6, 1e-5, 1e-4):
        q = r[2*t.D_supp > c]; print(f"   2D_A>{c:g}: {len(q)} 点、比 {q.min():.4f}〜{q.max():.4f}")
    t = d[nb & ~u & (d.D_supp > 0)]; r = t.a / (2*t.D_supp)
    for c in (0, 1e-6, 1e-5): 
        q = r[2*t.D_supp > c]; print(f" 切断 MPS 隣接 2D_A>{c:g}: {len(q)} 点、比>0.99 が {100*(q>.99).mean():.1f}%")
    t = d[on & u]; print(f" UHF オンサイト |Δ| {t.a.min():.3g}〜{t.a.max():.3g}、1-F {1-t.global_fid.max():.3g}〜{1-t.global_fid.min():.4g}、|Δ|/2D_A 中央値 {(t.a/(2*t.D_supp)).median():.4f}")
    b = d[(on | nb)]; print(f" 上界の超過(最大) 2D_A {(b.a-2*b.D_supp).max():.1e}  2√(1-F_A) {(b.a-2*np.sqrt((1-b.F_supp).clip(lower=0))).max():.1e}  2√(1-F) {(b.a-2*np.sqrt((1-b.global_fid).clip(lower=0))).max():.1e}  点数 {len(b)}")
    for lab, m in (("オンサイト", on), ("隣接", nb)):
        for sel, s in (("全種類", m), ("切断 MPS", m & ~u)):
            t = d[s & (1-d.F_supp > 1e-7) & (d.a > 1e-9)]; q = t.a/(1-t.F_supp)
            print(f" {lab}({sel}) |Δ|/(1-F_A): {q.min():.2g}〜{q.max():.2g}({np.log10(q.max()/q.min()):.1f} 桁)、傾き {np.polyfit(np.log(1-t.F_supp), np.log(t.a), 1)[0]:.3f}、{len(t)} 点")
    # UHF と、同程度の 1-F_A の切断 MPS の曲線との比
    t = d[on & ~u & (1-d.F_supp > 1e-7) & (d.a > 1e-9)]; p = np.polyfit(np.log10(1-t.F_supp), np.log10(t.a), 1)
    q = d[on & u]; print(" UHF の |Δ| が曲線より小さい桁数(四分位)", np.percentile(np.polyval(p, np.log10(1-q.F_supp)) - np.log10(q.a), [0,25,50,75,100]).round(2))
    for lab, m in (("オンサイト", on), ("隣接", nb)):
        for pr in ("UHF", "chi4"):
            g = d[m & (d.prior == pr)].groupby("U"); print(f" {lab} {pr} G/Gmax(中央値)", {k: (round(v.G.median(),2), round(v.G_max.median(),2), round(v.G.median()/v.G_max.median(),2)) for k, v in g}, "G<.99:", int((d[m & (d.prior==pr)].G < .99).sum()))
    g = d[on & u].groupby("U"); print(" UHF オンサイト |ε| 中央値", {k: round(v.eps.abs().median(), 4) for k, v in g})
q = D[(D.dim=="1D")&(D.geometry=="cylinder")&(D.U==12)&(D.prior=="UHF")&(D.observable=="ZZ onsite")&D.LX.isin([8,64])]
print(q[["LX","global_fid","F_supp","G"]])
print("==== 本文の数え方(583 点、87%、8 桁、5 桁)の再現と、同じ数え方での 1 次元の値")
for name, d in (("80 系", D), ("1 次元", D[D.dim == "1D"])):
    d = d.copy(); d["a"] = d.Delta.abs(); u = d.prior == "UHF"
    on, nb = d.observable == "ZZ onsite", d.observable == "ZZ up-up nb"
    bi = d.bipartite if d.bipartite.dtype == bool else d.bipartite == "true"
    t = d[on & ~u & bi]
    for c in (5e-12, 1e-11, 1e-10, 5e-10, 1e-9):
        q = t[t.D_supp > c]; r = q.a/(2*q.D_supp); print(f" {name} オンサイト D_A>{c:g}: {len(q)} 点 {r.min():.5f}〜{r.max():.5f}")
    for c in (1e-9, 1e-8, 1e-7, 1e-6, 1e-5):
        q = d[nb & (d.D_supp > c)]; print(f" {name} 隣接(UHF を含む) D_A>{c:g}: {len(q)} 点、比>0.99 が {100*(q.a/(2*q.D_supp) > .99).mean():.1f}%")
    for lab, m in (("オンサイト", on), ("隣接", nb)):
        for c in (0, 1e-8, 1.5e-8, 1e-7, 1e-6):
            q = d[m & (1-d.F_supp > c) & (d.a > 0)]; r = q.a/(1-q.F_supp); print(f" {name} {lab} 1-F_A>{c:g}: {np.log10(r.max()/r.min()):.1f} 桁({len(q)} 点)")
    print(" UHF |Δ|", d[on & u].a.min(), d[on & u].a.max())
print("==== 上界の緩さ(1 次元、上界 / |Δ| の中央値、|Δ|>1e-6)")
d = D[(D.dim == "1D") & D.observable.isin(["ZZ onsite", "ZZ up-up nb"])].copy(); d["a"] = d.Delta.abs(); d = d[d.a > 1e-6]
for lab, q in (("切断 MPS", d[d.prior != "UHF"]), ("UHF", d[d.prior == "UHF"])):
    print(" ", lab, "2D_A", round((2*q.D_supp/q.a).median(), 2), " 2√(1-F_A)", round((2*np.sqrt(1-q.F_supp)/q.a).median(), 2), " 2√(1-F)", round((2*np.sqrt(1-q.global_fid)/q.a).median(), 1))
