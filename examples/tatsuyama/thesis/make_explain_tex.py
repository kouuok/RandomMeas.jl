# 解説資料 explain_*.md を PDF 用の LaTeX に変換する。使い方: python make_explain_tex.py 入力.md 出力.tex のあと lualatex 出力.tex
import re, sys
src, out = sys.argv[1], sys.argv[2]
lines = open(src, encoding='utf-8').read().split('\n')

def esc(t):
    t = t.replace('\\', r'\textbackslash{}')
    for a, b in [('&', r'\&'), ('%', r'\%'), ('#', r'\#'), ('_', r'\_'), ('~', r'\textasciitilde{}'), ('^', r'\textasciicircum{}'), ('{', r'\{'), ('}', r'\}')]:
        t = t.replace(a, b)
    t = t.replace(r'\textbackslash\{\}', r'\textbackslash{}')
    return t

def inline(t):
    if '**' in t:
        ps = re.split(r'\*\*(.+?)\*\*', t)
        if len(ps) > 1:
            return ''.join(inline(p) if k % 2 == 0 else r'\textbf{' + inline(p) + '}' for k, p in enumerate(ps))
    # split out math and code first
    parts = re.split(r'(\$\$.+?\$\$|\$[^$]+?\$|`[^`]+`)', t)
    res = []
    for p in parts:
        if p.startswith('$'):
            res.append(p)
        elif p.startswith('`'):
            res.append(r'\texttt{' + esc(p[1:-1]) + '}')
        else:
            q = p
            links = []
            def lk(m):
                links.append((m.group(1), m.group(2))); return f'\x00{len(links)-1}\x00'
            q = re.sub(r'\[([^\]]+)\]\(([^)]+)\)', lk, q)
            bolds = []
            def bd(m):
                bolds.append(m.group(1)); return f'\x01{len(bolds)-1}\x01'
            q = re.sub(r'\*\*(.+?)\*\*', bd, q)
            q = esc(q)
            q = re.sub('\x01(\\d+)\x01', lambda m: r'\textbf{' + inline(bolds[int(m.group(1))]) + '}', q)
            q = re.sub('\x00(\\d+)\x00', lambda m: inline(links[int(m.group(1))][0]), q)
            res.append(q)
    return ''.join(res)

body = []
i = 0
para = []
def flush():
    global para
    if para:
        body.append(inline(' '.join(para)) + '\n'); para = []
while i < len(lines):
    l = lines[i]
    if l.startswith('```'):
        flush(); i += 1; code = []
        while not lines[i].startswith('```'):
            code.append(lines[i]); i += 1
        body.append('\\begin{Verbatim}[fontsize=\\small,frame=single]\n' + '\n'.join(code) + '\n\\end{Verbatim}\n')
        i += 1; continue
    mi = re.match(r'!\[(.*)\]\((.*)\)$', l)
    if mi:
        flush(); body.append('\\begin{center}\\includegraphics[width=0.86\\linewidth]{' + mi.group(2) + '}\\\\{\\small ' + inline(mi.group(1)) + '}\\end{center}\n'); i += 1; continue
    if l.startswith('$$'):
        flush()
        if l.strip().endswith('$$') and len(l.strip()) > 4:
            m = l.strip()[2:-2]
        else:
            m = l.strip()[2:]; i += 1
            while not lines[i].strip().endswith('$$'):
                m += '\n' + lines[i]; i += 1
            m += '\n' + lines[i].strip()[:-2]
        body.append('\\[' + m + '\\]\n'); i += 1; continue
    mh = re.match(r'(#+) (.*)', l)
    if mh:
        flush(); lev = len(mh.group(1))
        cmd = {1: 'title', 2: 'section*', 3: 'subsection*'}[lev]
        if lev == 1:
            body.append('{\\LARGE\\bfseries ' + inline(mh.group(2)) + '\\par}\\bigskip\n')
        else:
            body.append(f'\\{cmd}{{' + inline(mh.group(2)) + '}\n')
        i += 1; continue
    if l.strip() == '---':
        flush(); body.append('\\medskip\\hrule\\medskip\n'); i += 1; continue
    if l.startswith('|'):
        flush(); rows = []
        while i < len(lines) and lines[i].startswith('|'):
            cells = [c.strip() for c in re.split(r'(?<!\\)\|', lines[i].strip()[1:-1])]
            if not all(re.fullmatch(r':?-+:?', c) for c in cells):
                rows.append(cells)
            i += 1
        n = len(rows[0])
        spec = '|' + '|'.join(['>{\\raggedright\\arraybackslash}X'] * n) + '|'
        t = ['\\begin{center}\\small\\begin{tabularx}{\\linewidth}{' + spec + '}\\hline']
        for k, r in enumerate(rows):
            cells = [inline(c.replace('\\|', '|')) for c in r]
            if k == 0: cells = ['\\textbf{' + c + '}' for c in cells]
            t.append(' & '.join(cells) + r' \\ \hline')
        t.append('\\end{tabularx}\\end{center}')
        body.append('\n'.join(t) + '\n'); continue
    ml = re.match(r'(\s*)(- |\d+\. )(.*)', l)
    if ml:
        flush(); env = 'itemize' if ml.group(2) == '- ' else 'enumerate'
        items = []
        while i < len(lines):
            m2 = re.match(r'(\s*)(- |\d+\. )(.*)', lines[i])
            if m2: items.append(m2.group(3))
            elif lines[i].startswith('  ') and lines[i].strip() and items: items[-1] += ' ' + lines[i].strip()
            else: break
            i += 1
        body.append(f'\\begin{{{env}}}\n' + '\n'.join('\\item ' + inline(x) for x in items) + f'\n\\end{{{env}}}\n')
        continue
    if not l.strip():
        flush(); i += 1; continue
    para.append(l.strip()); i += 1
flush()
pre = r'''\documentclass[a4paper,11pt]{ltjsarticle}
\usepackage[hiragino-pron]{luatexja-preset}
\usepackage[margin=22mm]{geometry}
\usepackage{graphicx}
\usepackage{amsmath,amssymb,tabularx,array,fancyvrb}
\usepackage[hidelinks]{hyperref}
\setlength{\parindent}{0pt}\setlength{\parskip}{0.6em}
\begin{document}
'''
open(out, 'w', encoding='utf-8').write(pre + '\n'.join(body) + '\n\\end{document}\n')
