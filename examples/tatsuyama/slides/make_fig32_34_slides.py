"""図 3.2、3.3、3.4 を説明する発表スライド(各 1 枚、計 3 枚)を作る。
既存の図 thesis/figures/*.png と論文本文に書かれた数値だけを使う。新しい計算はしない。
書式の関数は make_fig31_slide.py の前半(スライドを作り始める前まで)を読み込んで共用する。
出力: slides/fig32_34.pptx。手で編集したファイルを上書きするので、編集後は再実行しないこと。
"""
from pathlib import Path
HERE = Path(__file__).resolve().parent
_src = (HERE / "make_fig31_slide.py").read_text(encoding="utf-8").split("\nprs = Presentation()")[0]
exec(compile(_src, str(HERE / "make_fig31_slide.py"), "exec"))
FIGS = HERE.parent / "thesis" / "figures"

SLIDES = [
 dict(title="忠実度が大きく下がっても、分散低減率が同じように下がるとは限らない", fig="fig_size.png", w=8.6,
  side=("なぜか", ["Δ = Tr[P(ρ_A − σ_A)]", "G を左右する期待値誤差 Δ は、観測量が作用する部分系 A だけで決まる",
                  "忠実度 F は系全体の量で、A から離れた場所の誤差も累積する"]),
  cols=[("(a) 忠実度 F", "χ_p=2:0.35 → 4.7×10⁻¹⁰\nχ_p=16:L=128 でも 0.82"),
        ("(b) オンサイト Z↑Z↓", "χ_p=2:2.2 で一定\nχ_p=4:43.9 → 10.5(L=32)、以後ほぼ一定"),
        ("(c) 隣接 Z↑Z↑", "χ_p≥8:上限値とともに増加\nχ_p=2 > χ_p=4(隣の強い結合では逆)")],
  concl="調べた範囲では、忠実度 F だけから分散低減率 G は予測できない",
  foot="1 次元開放端鎖、U=4、半充填、中央のサイト、n_m=100、切断 MPS。式(2.11)による値。L=128 の目標状態は基底状態に未収束",
  notes="話す順番(1 分程度。言い回しは自分で考える)\n1. 確かめたいこと。横軸 L、(a) の縦軸 F、(b)(c) の縦軸 G\n2. (a) F は L とともにどうなるか、それはなぜか\n3. (b)(c) G はどうなるか、それはなぜか\n4. 結論。どの範囲で言えることか\n質問への備え:χ_p=4 の G は小さい L で大きく変わる(理由は解析していない)/(c) で上限値が増える理由/(c) で χ_p=2 が χ_p=4 を上回る理由(z 方向の相関だけが真の値に近い。隣の強い結合では逆。内訳を調べたのは L=8 だけ)"),
 dict(title="期待値誤差の最もきつい上界を与えるのは、部分系 A のトレース距離", fig="fig_indicators_1d.png", w=8.6,
  side=("上界の関係", ["|Δ| ≤ 2D_A ≤ 2√(1−F_A)", "≤ 2√(1−F)  (式(3.3)、図の破線)", "F、F_A の上界は D_A より緩い",
                     "F が十分高ければ必ず G>1。低くても G>1 はありうる"]),
  cols=[("(a) 大域的な忠実度", "同じ 1−F でも |Δ| は数桁にわたって分布"),
        ("(b) 局所的な忠実度", "切断 MPS は傾き約 1/2\n(1−F_A は差の 2 次、Δ は 1 次)"),
        ("(c) 局所的なトレース距離", "切断 MPS のオンサイトは等号\nUHF は直線より下(比の中央値 0.029)")],
  concl="D_A は |Δ| の最良の上界。ただし上界であり、UHF では |Δ| を大きく見積もる",
  foot="厳密な目標状態が得られる 1 次元の 56 系(14 通りの鎖 × U=2, 4, 8, 12)、半充填、中央のサイト。等号は切断 MPS の 399 点(2D_A>10⁻⁹)で確認",
  notes="話す順番(1 分程度。言い回しは自分で考える)\n1. 3 枚に共通の縦軸 |Δ| と、それぞれの横軸\n2. (a) なぜ対応が悪いか\n3. (b) なぜ傾きが 1/2 か\n4. (c) なぜ直線に乗るか、UHF はなぜ下にずれるか\n5. 破線(忠実度による上界)が十分条件であって必要条件でないこと\n6. 結論\n質問への備え:等号が成り立つ条件(粒子正孔対称性)/隣接 Z↑Z↑ で比が 1 に近い理由は解析していない"),
 dict(title="強結合では、平均場近似(UHF)は電荷の観測量に強く、スピンに弱い", fig="fig_priors_U_1d.png", w=7.61,
  side=("なぜか", ["電荷:強結合で二重占有が (t/U)² に比例して減り、Z↑Z↓ の相対誤差も小さくなる",
                  "スピン:① 向きを 1 つに選ぶ(回転平均で解消)",
                  "② 量子的な一重項相関を再現しない(回転平均でも残る)"]),
  cols=[("(a) 電荷:オンサイト Z↑Z↓", "UHF:U≥4 で上限値の約 8 割以上\nU=12 で G=470(上限値 558)"),
        ("(b) スピン:隣接 Z↑Z↑", "UHF:U≥8 で G<2\n56 系中 9 系で G<0.99(分散が増大)"),
        ("回転平均(UHF-sym)", "分散が増大する系は 9 → 0\nただし U=12 で G=6.0(上限値 41.0)")],
  concl="同じ参照状態でも、分散低減率は観測量によって 2 桁以上異なる",
  foot="厳密な目標状態が得られる 1 次元の 56 系。各点は各 U の 14 系の中央値。半充填、中央のサイト、n_m=100",
  notes="話す順番(1 分程度。言い回しは自分で考える)\n1. 横軸 U/t、縦軸 G、点線と G=1 の線の意味\n2. (a) UHF が上限値に近づく理由\n3. (b) UHF が低い 2 つの理由。どちらが回転平均で直るか\n4. 結論\n質問への備え:d の相対誤差は 28% のまま。なぜ Z↑Z↓ の誤差は小さくなるか/U=2 では逆で、UHF の G は電荷 2.3、スピン 14.8"),
]

prs = Presentation()
prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
for d in SLIDES:
    s = prs.slides.add_slide(prs.slide_layouts[5])
    t = s.shapes.title
    t.left, t.top, t.width, t.height = Inches(0.5), Inches(0.3), Inches(12.33), Inches(0.8)
    t.text_frame.text = ""
    add_runs(t.text_frame.paragraphs[0], d["title"], 26, True, INK)
    t.text_frame.paragraphs[0].alignment = 1
    pic = s.shapes.add_picture(str(FIGS / d["fig"]), Inches(0.5), Inches(1.2), width=Inches(d["w"]))
    pic.name = d["fig"]
    pic._element.nvPicPr.cNvPr.set("descr", d["title"])
    x = 0.5 + d["w"] + 0.25; w = 12.83 - x
    panel(s, x, 1.25, w, 3.6, "理由の枠")
    head, lines = d["side"]
    textbox(s, x + 0.1, 1.32, w - 0.2, 3.45, [[(head, 16, True, INK)]] + [[(l, 16, False, INK)] for l in lines], "理由")
    for k, (h, b) in enumerate(d["cols"]):
        textbox(s, 0.5 + k * 4.15, 5.0, 4.03, 1.1,
                [[(h, 15, True, INK)]] + [[(l, 13, False, INK)] for l in b.split("\n")], f"読み方{k + 1}")
    panel(s, 0.5, 6.2, 12.33, 0.55, "結論の枠")
    textbox(s, 0.65, 6.2, 12.03, 0.55, [[(d["concl"], 16, True, INK)]], "結論", anchor=MSO_ANCHOR.MIDDLE)
    textbox(s, 0.5, 6.85, 12.33, 0.4, [[(d["foot"], 11, False, MUTED)]], "脚注")
    s.notes_slide.notes_text_frame.text = d["notes"]
prs.save(HERE / "fig32_34.pptx")
print("saved")
