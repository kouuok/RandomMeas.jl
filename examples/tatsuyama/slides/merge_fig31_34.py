"""図 3.1〜3.4 のスライド(計 4 枚)を 1 つのファイルにまとめる。
fig31_nm.pptx と fig32_34.pptx の中身をそのまま写すので、2 つのファイルでの手直しは引き継がれる。
変更点は 2 つ: 各スライドの左上に図番号を付け、図 3.1 のタイトルの文字を他の 3 枚(26 pt)にそろえる。
出力: fig31_34_1d.pptx(1 次元の 56 系に絞った版。以前の fig31_34.pptx は残す)。手で編集した fig31_34_1d.pptx を上書きするので、編集後は再実行しないこと。
"""
import copy, io
from pathlib import Path
HERE = Path(__file__).resolve().parent
_src = (HERE / "make_fig31_slide.py").read_text(encoding="utf-8").split("\nprs = Presentation()")[0]
exec(compile(_src, str(HERE / "make_fig31_slide.py"), "exec"))

prs = Presentation(HERE / "fig31_nm.pptx")
for old in Presentation(HERE / "fig32_34.pptx").slides:
    new = prs.slides.add_slide(prs.slide_layouts.get_by_name(old.slide_layout.name))
    for sh in list(new.shapes):
        sh._element.getparent().remove(sh._element)
    for sh in old.shapes:
        el = copy.deepcopy(sh._element)
        for blip in el.iter(qn("a:blip")):
            blob = old.part.related_part(blip.get(qn("r:embed"))).blob
            blip.set(qn("r:embed"), new.part.get_or_add_image_part(io.BytesIO(blob))[1])
        new.shapes._spTree.append(el)
    new.notes_slide.notes_text_frame.text = old.notes_slide.notes_text_frame.text

for r in prs.slides[0].shapes.title.text_frame.paragraphs[0].runs:
    r.font.size = Pt(26)
prs.slides[0].shapes.title.height = Inches(0.8)
for k, s in enumerate(prs.slides, 1):
    textbox(s, 0.5, 0.08, 3, 0.3, [[(f"図 3.{k}", 12, True, MUTED)]], "図番号")
prs.save(HERE / "fig31_34_1d.pptx")
print("saved", len(prs.slides), "slides")
