"""予稿(A4・余白25mm・MS明朝/Times New Roman・本文11pt・20行以内)を Word 形式で作る。
実行: /opt/anaconda3/bin/python3 make_yoko.py  → yoko_draft.docx
"""
import unicodedata
from docx import Document
from docx.shared import Pt, Mm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

TITLE = ["近似的な参照状態を用いたランダム測定による", "ハバード模型の局所物理量の効率的な推定"]
AUTHOR = "龍山 昊平　〇〇研究室（物理学専攻）"   # 研究室名は要確認

# 本文。1要素 = 1段落(先頭は全角1字下げ)。下付き・上付きは (text, 'sub'/'sup') で書く。
BODY = [
    ["量子計算機で生成した多体量子状態から物理量を推定するには、多数の測定が必要である。"
     "ランダムな基底で測定する classical shadow 法に、古典計算で求めた近似参照状態を組み合わせて"
     "推定の分散を減らす common randomized measurements（CRM）法が提案されている[1]。"
     "本研究では、近似参照状態のどのような性質が分散の低減率を決めるかを、"
     "半充填のハバード模型の基底状態を対象に調べた。"],
    ["厳密な基底状態が得られる 80 系と、256 量子ビットまでの 1 次元鎖について、分散の厳密な表式を用いて解析し、"
     "次の結果を得た。(1) 近似参照状態の大域的な忠実度は系の大きさとともに大きく減少するが、"
     "局所観測量の分散低減率はそれに伴って減少しない。分散低減率を決める期待値誤差は、"
     "観測量の台に縮約した密度行列だけで決まるためである。"
     "(2) 縮約密度行列のトレース距離は期待値誤差の最良の上界を与え、半充填のオンサイト観測量では"
     "粒子正孔対称性により等号が成り立つ。一方、局所的な忠実度は期待値誤差の指標にならない。"
     "(3) 同じ近似参照状態でも、分散低減率は観測量によって 2 桁以上異なる。平均場近似は、"
     "オンサイトの電荷の相関では強結合領域で相対誤差が (", ("t", "i"), "/", ("U", "i"), ")", ("2", "sup"),
     " に比例して小さくなり、上限に近い分散低減率を与える。しかしスピンの相関では、"
     "スピンの向きを特定の方向に選ぶことと、量子的な一重項相関を再現しないことにより、分散をほとんど減らさない。"],
    ["以上より、近似参照状態は、系全体としての近さではなく、推定する観測量の台の上での期待値の精度に基づいて選ぶべきである。"],
]
REF = "[1] B. Vermersch et al., PRX Quantum 5, 010352 (2024)."

MINCHO, TIMES = "MS 明朝", "Times New Roman"

def set_font(run, size):
    run.font.name = TIMES
    run.font.size = Pt(size)
    rpr = run._element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    rfonts.set(qn("w:eastAsia"), MINCHO)
    rfonts.set(qn("w:ascii"), TIMES)
    rfonts.set(qn("w:hAnsi"), TIMES)

def para(doc, align=None, indent=False):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_before = Pt(0); pf.space_after = Pt(0)
    if align: p.alignment = align
    if indent: pf.first_line_indent = Pt(11)
    return p

def add(p, piece, size):
    if isinstance(piece, tuple):
        text, kind = piece
        r = p.add_run(text); set_font(r, size)
        if kind == "sub": r.font.subscript = True
        if kind == "sup": r.font.superscript = True
        if kind == "i": r.font.italic = True
    else:
        r = p.add_run(piece); set_font(r, size)

doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Mm(210), Mm(297)
for m in ("top_margin", "bottom_margin", "left_margin", "right_margin"):
    setattr(sec, m, Mm(25))
st = doc.styles["Normal"]
st.font.name = TIMES; st.font.size = Pt(11)
st.element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), MINCHO)

for line in TITLE:
    add(para(doc, WD_ALIGN_PARAGRAPH.CENTER), line, 14)
add(para(doc, WD_ALIGN_PARAGRAPH.CENTER), AUTHOR, 12)
add(para(doc), "", 11)                      # 1行空白
for pieces in BODY:
    p = para(doc, WD_ALIGN_PARAGRAPH.JUSTIFY, indent=True)
    for pc in pieces: add(p, pc, 11)
add(para(doc), REF, 11)
doc.core_properties.title = "予稿"; doc.core_properties.author = ""
doc.save("yoko_draft.docx")

# 行数の目安: 本文幅 160mm、11pt の全角 1 字 ≈ 3.88mm → 1 行 ≈ 41 全角字。半角は 0.5 字とみなす。
def width(s):
    return sum(1 if unicodedata.east_asian_width(c) in "WFA" else 0.5 for c in s)
total = 0
for pieces in BODY + [[REF]]:
    s = "".join(pc if isinstance(pc, str) else pc[0] for pc in pieces)
    w = width(s) + (1 if pieces is not BODY else 0)
    n = -(-int(w + 1) // 41)
    total += n
    print(f"{w:6.1f} 字 → {n} 行")
print("本文の行数(目安・参考文献含む):", total)
