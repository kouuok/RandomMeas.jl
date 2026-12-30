"""図 3.1(分散低減率 G と n_m)を説明する発表スライド 1 枚を作る。

既存の図 thesis/figures/fig_nm.png と、論文本文(第 3.1 節)に書かれた数値だけを使う。新しい計算はしない。
出力: slides/fig31_nm.pptx(PowerPoint で編集できる)。
実行: python-pptx が入った Python で  python slides/make_fig31_slide.py
"""
import re
from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

HERE = Path(__file__).resolve().parent
FIG = HERE.parent / "thesis" / "figures" / "fig_nm.png"
OUT = HERE / "fig31_nm.pptx"

LATIN, EA = "Arial", "Hiragino Sans"
INK, MUTED = RGBColor(0x22, 0x22, 0x22), RGBColor(0x60, 0x60, 0x60)
BOX = RGBColor(0xF1, 0xF3, 0xF5)
# 図 3.1 の線の色(crm_fig_thesis_v2.py の C と同じ)
BLUE, ORANGE, GREEN = RGBColor(0x2A, 0x78, 0xD6), RGBColor(0xEB, 0x68, 0x34), RGBColor(0x1B, 0xAF, 0x7A)


def style(run, size, bold=False, color=INK):
    f = run.font
    f.size, f.bold, f.color.rgb, f.name = Pt(size), bold, color, LATIN
    rpr = run._r.get_or_add_rPr()
    for tag in ("a:ea", "a:cs"):
        el = rpr.find(qn(tag))
        if el is None:
            el = rpr.makeelement(qn(tag), {})
            rpr.append(el)
        el.set("typeface", EA)


def textbox(slide, x, y, w, h, paras, name, anchor=MSO_ANCHOR.TOP):
    """paras: [[(text, size, bold, color), ...], ...] 1 要素が 1 段落。"""
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tb.name = name
    tf = tb.text_frame
    tf.word_wrap, tf.vertical_anchor = True, anchor
    tf.margin_left = tf.margin_right = Inches(0.08)
    for i, runs in enumerate(paras):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.space_after = Pt(4)
        for text, size, bold, color in runs:
            add_runs(p, text, size, bold, color)
    return tb


SUB = re.compile(r"_\{([^}]*)\}|_([A-Za-z0-9]+)")


def add_runs(p, text, size, bold, color):
    """'n_m' や 'G_{max}' の '_' 以降を下付き文字にして段落に追加する。"""
    pos = 0
    for m in SUB.finditer(text):
        for t, sub in ((text[pos:m.start()], False), (m.group(1) or m.group(2), True)):
            if not t:
                continue
            r = p.add_run()
            r.text = t
            style(r, size, bold, color)
            if sub:
                r._r.get_or_add_rPr().set("baseline", "-25000")
        pos = m.end()
    if text[pos:]:
        r = p.add_run()
        r.text = text[pos:]
        style(r, size, bold, color)


def panel(slide, x, y, w, h, name):
    s = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    s.name = name
    s.adjustments[0] = 0.06
    s.fill.solid(); s.fill.fore_color.rgb = BOX
    s.line.fill.background()
    s.shadow.inherit = False
    return s


def dot(slide, x, y, color, name):
    s = slide.shapes.add_shape(MSO_SHAPE.OVAL, Inches(x), Inches(y), Inches(0.22), Inches(0.22))
    s.name = name
    s.fill.solid(); s.fill.fore_color.rgb = color
    s.line.fill.background()
    s.shadow.inherit = False


prs = Presentation()
prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
slide = prs.slides.add_slide(prs.slide_layouts[5])  # Title Only

# タイトル(レイアウトのタイトル枠を使う)
title = slide.shapes.title
title.left, title.top, title.width, title.height = Inches(0.5), Inches(0.3), Inches(12.33), Inches(0.9)
tf = title.text_frame
tf.text = ""
add_runs(tf.paragraphs[0], "参照状態が正確なら、CRM 法の分散低減率は n_m とともに増大する", 28, True, INK)
tf.paragraphs[0].alignment = 1  # 左揃え

# 左:図 3.1(縦横比 1170:1050 を保つ)
h = 5.35
slide.shapes.add_picture(str(FIG), Inches(0.5), Inches(1.3), height=Inches(h)).name = "図3.1"

# 右上:分散低減率の式
X, W = 6.75, 6.08
panel(slide, X, 1.3, W, 1.2, "式の枠")
textbox(slide, X + 0.15, 1.36, W - 0.3, 1.1, [
    [("分散低減率  ", 16, True, INK), ("G = Var[標準] / Var[CRM]", 16, False, INK)],
    [("  = (8x² + v_s) / (8Δ² + v_s)", 16, False, INK)],
    [("x:真の期待値、Δ:期待値誤差、v_s = 9(1−x²)/n_m:ショットノイズ", 12, False, MUTED)],
], "式")

# 右中:3 本の線の読み方
rows = [
    (BLUE, "オンサイト Z↑Z↓(χ_p=32)", "Δ≈0 → 上限値 G_max に到達。n_m=100 で G≈51"),
    (ORANGE, "オンサイト Z↑Z↓(χ_p=4)", "|Δ|=0.034 → 頭打ち。n_m=1000 で G=192(上限値 500)"),
    (GREEN, "隣接 Z↑Z↑(χ_p=32)", "|x|=0.34 と小さく上限値が低い。n_m=100 で G≈13"),
]
y = 2.95
for k, (c, head, body) in enumerate(rows):
    dot(slide, X + 0.05, y + 0.1, c, f"色{k + 1}")
    textbox(slide, X + 0.4, y, W - 0.4, 0.95, [
        [(head, 15, True, INK)],
        [(body, 14, False, INK)],
    ], f"系列{k + 1}")
    y += 1.0

# 右下:結論
panel(slide, X, 6.0, W, 0.75, "結論の枠")
textbox(slide, X + 0.15, 6.0, W - 0.3, 0.75, [
    [("G を決めるのは、期待値誤差 Δ と上限値 G_{max}", 15, True, INK)],
], "結論", anchor=MSO_ANCHOR.MIDDLE)

# 脚注
textbox(slide, 0.5, 6.85, 12.33, 0.45, [
    [("1 次元開放端鎖 L=8、U=4、半充填、中央のサイト。線:厳密な式(2.11)、点:測定の模擬(n_u=50)。"
      "n_m を共通にした比較(総ショット数を共通にすると約 1.5 倍)", 11, False, MUTED)],
], "脚注")

# 発表者ノート:話す要点だけ(文章は自分の言葉で作る)
slide.notes_slide.notes_text_frame.text = (
    "話す順番(1 分程度。言い回しは自分で考える)\n"
    "1. 横軸と縦軸の意味。縦軸は何の比で、大きいと何がうれしいか\n"
    "2. 青:なぜ n_m とともに増えるか(標準法に何が残り、CRM 法で何が減るか)\n"
    "3. 橙:なぜ n_m が大きいところで上限値から離れるか\n"
    "4. 緑:なぜ参照状態がほぼ厳密でも G が小さいか\n"
    "5. まとめ:G は Δ と上限値 G_max で決まる\n"
    "質問への備え:総ショット数をそろえた比較(約 1.5 倍)/点が線からずれる理由(反復回数が少ない)"
)

prs.save(OUT)
print("saved", OUT)
