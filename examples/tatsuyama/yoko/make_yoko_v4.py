"""yoko_draft_v3.docx の本文に、確認事項への先生の回答を反映して yoko_draft_v4.docx(提出用、注記なし)を作る。
  1. 「純度などの多コピーの物理量に対し」→「純度などの密度行列の非線形関数を推定する際に」
  2. 題目は変えない  3. 予稿の用語は「物理量」のまま(修論とは文脈に応じて使い分ける)"""
import math, docx
from make_yoko_v3 import P1, set_text, lines
A, B = "純度などの多コピーの物理量に対し、", "純度などの密度行列の非線形関数を推定する際に、"
d = docx.Document("yoko_draft_v3.docx"); ps = d.paragraphs
assert ps[4].text == P1 and P1.count(A) == 1 and ps[9].text.startswith("【添削版からの変更点】")
set_text(ps[4], P1.replace(A, B))
for p in ps[9:]: p._p.getparent().remove(p._p)
d.save("yoko_draft_v4.docx")
print("本文の行数の目安:", [math.ceil(lines(p.text)) for p in d.paragraphs[4:7]])
