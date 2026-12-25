"""添削版 (yoko_draft_rev.docx) の変更履歴を反映し、修正案と確認事項を加えて yoko_draft_v3.docx を作る。
使い方: python make_yoko_v3.py <添削版.docx>"""
import sys, copy, unicodedata
import docx
from docx.shared import Pt
W = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
P1 = ("量子計算機で生成した多体量子状態の物理量を推定するには、多数の測定が必要となる。各量子ビットをランダムに選んだ基底で測定し、"
      "同一の測定データから多数の物理量を推定する classical shadow 法[1]に、古典計算で求めた近似的な参照状態を組み合わせて推定の分散を低減する "
      "common randomized measurements（CRM）法が提案されている[2]。文献[2]では、純度などの多コピーの物理量に対し、"
      "参照状態と推定対象の量子状態の近さを表す忠実度が、参照状態の精度の指標として用いられている。"
      "しかし、局所物理量の推定においても忠実度が適切な指標であるかは自明でない。")
P2 = ("そこで本研究では、半充填の 1 次元ハバード模型の基底状態を対象に、相互作用強度や系サイズを変化させ、"
      "参照状態の精度と局所物理量の分散低減率の関係を調べた。結合次元 2 の行列積状態を参照状態とすると、"
      "大域的な忠実度は鎖長とともに大きく低下したが、系の中央の局所物理量の分散低減率に同様の低下は見られなかった。"
      "分散低減率を左右する、参照状態と推定対象の状態の間の期待値の誤差が、物理量が作用する部分系の縮約密度行列だけで決まるためである。"
      "この誤差の上界は縮約状態間のトレース距離から得られ、局所的な忠実度から得られる上界はこれより緩い。"
      "また、強結合領域の平均場近似は、電荷に関する物理量では二重占有の抑制により誤差が小さく、分散を大きく低減した。"
      "一方、スピンに関する物理量では、量子的なスピン相関を十分に再現できないため、低減は小さかった。")
HEAD_C = "【添削版からの変更点】（提出前にこの行から下を削除）"
C = ["1. 第 1 段落の最後の文「そこで本研究では、半充填のハバード模型の…調べた。」を削除しました。第 2 段落の最初の文と重複していたためです。",
     "2. 第 1 段落の文献[2]の説明に「純度などの多コピーの物理量に対し、」を戻しました（確認事項 1）。",
     "3. 第 2 段落の「忠実度は鎖長とともに」を「大域的な忠実度は鎖長とともに」にしました。後に出てくる局所的な忠実度と区別するためです。",
     "4. 第 2 段落の「参照状態と推定対象の状態の期待値の差」を「参照状態と推定対象の状態の間の期待値の誤差」にしました。直後の「この誤差」と、結論の「期待値の誤差」に用語をそろえるためです。",
     "5. 第 2 段落の「観測量が作用する部分系」を「物理量が作用する部分系」にしました。用語を「物理量」に統一するためです。",
     "6. 読点と空白を整えました（「分散低減率を左右する」の後に読点を追加、「[2]」の後の空白を削除、「1次元」を「1 次元」に変更）。"]
HEAD = "【確認事項】"
Q = ["1. 文献[2]の説明に「純度などの多コピーの物理量に対し、」を戻してよいでしょうか。文献[2]は、単一パウリ文字列の分散は期待値の誤差で表しており、"
     "忠実度をすべての物理量の指標としているわけではないためです。",
     "2. 題名を「1 次元ハバード模型の局所物理量の効率的な推定」のように、1 次元と明記する形に変えるべきでしょうか。変える場合は、修士論文の題名もそろえますか。"]

def set_text(p, t):
    for c in list(p._p):
        if c.tag != W + 'pPr': p._p.remove(c)
    return p.add_run(t)
def lines(t, n=160 / (11 * 25.4 / 72)):   # 本文幅 160 mm、11 pt での行数の目安
    return (sum(1 if unicodedata.east_asian_width(c) in 'WFA' else .5 for c in t) + 1) / n

if __name__ == "__main__":
    d = docx.Document(sys.argv[1]); ps = d.paragraphs
    assert ps[4].text.startswith("量子計算機") and ps[7].text.startswith("[1]")
    set_text(ps[4], P1); set_text(ps[5], P2)
    for head, items in ((HEAD_C, C), (HEAD, Q)):
        p = d.add_paragraph(); p.add_run(head).bold = True
        p.paragraph_format.space_before = Pt(12)
        for q in items:
            p = d.add_paragraph(q); p.paragraph_format.space_after = Pt(4)
    x = d.element.xml
    assert '<w:ins ' not in x and '<w:del ' not in x
    d.save("yoko_draft_v3.docx")
    import math
    print("本文の行数の目安:", [math.ceil(lines(p.text)) for p in d.paragraphs[4:7]])
    for p in d.paragraphs: print(p.text)
