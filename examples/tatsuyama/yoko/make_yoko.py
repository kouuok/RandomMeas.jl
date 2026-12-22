"""予稿(A4・余白25mm・MS明朝/Times New Roman・本文11pt・20行以内)を Word 形式で作る。
書式は 2020 年度の修論予稿集(物性グループ)に合わせた:
  表題は太字・中央、その直下に「氏名　研究室名（物理学専攻）」、1 行空けて本文。
  本文は段落ごとに 1 字下げ。参考文献は "et al." を斜体、巻を太字。
実行: /opt/anaconda3/bin/python3 make_yoko.py  → yoko_draft.docx
本文中の {i:..} は斜体、{sup:..} は上付き、{b:..} は太字。
"""
import re, unicodedata
from docx import Document
from docx.shared import Pt, Mm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

TITLE = ["近似的な参照状態を用いたランダム測定による", "ハバード模型の局所物理量の効率的な推定"]
AUTHOR = "龍山 昊平　凝縮系量子計算グループ（物理学専攻）"

BODY = [
    "量子計算機で生成した多体量子状態の物理量を推定するには、多数の測定が必要となる。"
    "各量子ビットをランダムに選んだ基底で測定し、1 組のデータから多数の物理量を推定する classical shadow 法[1]に、古典計算で求めた近似的な参照状態を組み合わせて"
    "推定の分散を低減する common randomized measurements（CRM）法が提案されている[2]。"
    "しかし、参照状態のどのような性質が分散の低減率を決めるのかは明らかでない。"
    "そこで本研究では、半充填のハバード模型の基底状態を対象にこれを調べた。",

    "分散の厳密な表式を用いて、厳密な基底状態が得られる 80 系と、最大 256 量子ビットの 1 次元鎖を解析した。"
    "その結果、次のことが分かった。(1) 鎖の長さを {i:L} = 8 から 128 に伸ばすと、結合次元 2 の参照状態と"
    "真の状態の忠実度は 0.35 から 4.7×10{sup:−10} まで減少するが、中央のサイトの電荷相関の分散低減率は"
    " 2.2 のまま変わらない。分散低減率は、観測量が作用する部分に縮約した密度行列だけで決まるためである。"
    "(2) 縮約した密度行列どうしのトレース距離は期待値の誤差の最良の上界を与え、半充填のオンサイトの観測量では"
    "粒子正孔対称性により等号が成り立つ。(3) 同じ参照状態でも、分散低減率は観測量によって 2 桁以上異なる。"
    "平均場近似は、{i:U}/{i:t} = 12 のオンサイトの電荷相関では上限値 555 に近い 465 の分散低減率を与えるが"
    "（20 系の中央値）、隣接サイトのスピン相関では 2 未満にとどまる。",

    "以上の結果は、参照状態を系全体の近さではなく、推定する観測量の期待値の精度に基づいて"
    "選ぶべきであることを示している。",
]
REFS = ["[1] H.-Y. Huang {i:et al.}, Nat. Phys. {b:16}, 1050 (2020).",
        "[2] B. Vermersch {i:et al.}, PRX Quantum {b:5}, 010352 (2024)."]

MINCHO, TIMES = "ＭＳ 明朝", "Times New Roman"

def set_font(run, size, bold=False):
    run.font.name = TIMES; run.font.size = Pt(size); run.font.bold = bold
    rf = run._element.get_or_add_rPr().get_or_add_rFonts()
    rf.set(qn("w:eastAsia"), MINCHO); rf.set(qn("w:ascii"), TIMES); rf.set(qn("w:hAnsi"), TIMES)

def para(doc, align=None, indent=False):
    p = doc.add_paragraph(); pf = p.paragraph_format
    pf.space_before = Pt(0); pf.space_after = Pt(0)
    if align is not None: p.alignment = align
    if indent: pf.first_line_indent = Pt(11)
    return p

def add_marked(p, text, size, bold=False):
    for tok in re.split(r"(\{[a-z]+:[^}]*\})", text):
        if not tok: continue
        m = re.fullmatch(r"\{([a-z]+):([^}]*)\}", tok)
        r = p.add_run(m.group(2) if m else tok); set_font(r, size, bold)
        if m:
            k = m.group(1)
            if k == "i": r.font.italic = True
            if k == "sup": r.font.superscript = True
            if k == "b": r.font.bold = True

def plain(text):
    return re.sub(r"\{[a-z]+:([^}]*)\}", r"\1", text)

doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Mm(210), Mm(297)
for m in ("top_margin", "bottom_margin", "left_margin", "right_margin"):
    setattr(sec, m, Mm(25))
st = doc.styles["Normal"]
st.font.name = TIMES; st.font.size = Pt(11)
st.element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), MINCHO)
st.paragraph_format.space_after = Pt(0)

for line in TITLE:
    add_marked(para(doc, WD_ALIGN_PARAGRAPH.CENTER), line, 14, bold=True)
add_marked(para(doc, WD_ALIGN_PARAGRAPH.CENTER), AUTHOR, 12)
add_marked(para(doc), "", 11)                     # 1 行空白
for t in BODY:
    add_marked(para(doc, WD_ALIGN_PARAGRAPH.JUSTIFY, indent=True), t, 11)
for t in REFS:
    add_marked(para(doc, WD_ALIGN_PARAGRAPH.LEFT), t, 11)
doc.core_properties.title = "予稿"; doc.core_properties.author = ""
doc.save("yoko_draft.docx")

# 行数の目安: 本文幅 160 mm、11 pt の全角 1 字 ≈ 3.88 mm → 1 行 ≈ 41 全角字。半角は 0.5 字とみなす。
def width(s):
    return sum(1 if unicodedata.east_asian_width(c) in "WFA" else 0.5 for c in s)
total = 0
for t in BODY + REFS:
    w = width(plain(t)) + (1 if t in BODY else 0)
    n = -(-int(w + 0.999) // 41); total += n
    print(f"{w:6.1f} 字 → {n} 行")
print("本文+参考文献の行数(目安):", total)
