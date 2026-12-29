#!/usr/bin/env python3
"""Flatten the Book 3 LaTeX sources into one pandoc-friendly file.

Reproduces LaTeX's numbering (chapters, sections, equations, figures, tables,
theorems, bibliography) as literal text, because pandoc's own counters do not
follow the book (parts I-IV, chapters 1-16, appendix A).
Usage: prep.py <book_dir> <out.tex>
"""
import re, sys, os

src, out = sys.argv[1], sys.argv[2]
rd = lambda f: open(os.path.join(src, f), encoding='utf-8').read()

def strip_comments(s):
    return re.sub(r'(?<!\\)%.*', '', s)

main = strip_comments(rd('main.tex'))
body = main.split(r'\begin{document}')[1].split(r'\end{document}')[0]

# ---- assemble, with markers for the numbering regime -----------------------
parts = []
for line in body.split('\n'):
    m = re.search(r'\\input\{(\w+)\}', line)
    if m:
        parts.append(strip_comments(rd(m.group(1) + '.tex')))
    elif r'\mainmatter' in line: parts.append('@@MODE chapter@@')
    elif r'\appendix' in line: parts.append('@@MODE appendix@@')
    elif r'\backmatter' in line: parts.append('@@MODE back@@')
    elif 'ISBN' in line:  # print edition only
        continue
    elif re.search(r'\\(title\{|author\{|date\{|renewcommand|frontmatter|maketitle|thispagestyle|vspace|normalsize|cleardoublepage|clearpage|tableofcontents|phantomsection)', line):
        continue
    else:
        parts.append(line)
text = '\n'.join(parts)

# copyright page gets a heading of its own
text = text.replace(r'\noindent\small', '\\chapter*{Copyright}\n', 1)

# ---- brace helper ----------------------------------------------------------
def group(s, i):
    """s[i] == '{' -> (content, index after closing brace)"""
    assert s[i] == '{', s[i:i+40]
    d = 0
    for j in range(i, len(s)):
        if s[j] == '{' and s[j-1] != '\\': d += 1
        elif s[j] == '}' and s[j-1] != '\\':
            d -= 1
            if d == 0: return s[i+1:j], j+1
    raise ValueError('unbalanced')

# ---- Book 3 constructs ------------------------------------------------------
def unwrap(cmd, n, fn):
    global text
    while True:
        m = re.search(re.escape(cmd) + r'(?=\{)', text)
        if not m: return
        args, j = [], m.end()
        for _ in range(n):
            while text[j] in ' \n%': j += 1
            a, j = group(text, j); args.append(a)
        text = text[:m.start()] + fn(*args) + text[j:]
text = text.replace('\\cleardoublepage', '')
_p = iter(['I', 'II', 'III', 'IV', 'V', 'VI', 'VII'])
unwrap(r'\part', 1, lambda t: '\\chapter*{Part %s. %s}' % (next(_p), t))
unwrap(r'\partintro', 1, lambda t: '\\begin{partintro}\n' + t + '\n\\end{partintro}\n')
unwrap(r'\headedtable', 2, lambda a, b: a + '\n\n' + b)
text = re.sub(r'\\fbox\{\\parbox\{[^{}]*\}', r'\\fboxpar{', text).replace(r'\fboxpar{{', r'\fboxpar{{')
unwrap(r'\fboxpar', 1, lambda t: '\\begin{tcolorbox}\n' + group(t.strip(), 0)[0] + '\n\\end{tcolorbox}\n')
text = re.sub(r'\\setlength\{\\\w+\}\{[^{}]*\}%?|\\renewcommand\{\\arraystretch\}\{[^{}]*\}|\\rule\[[^\]]*\]\{[^{}]*\}\{[^{}]*\}', '', text)
text = re.sub(r'\\small\b', '', text)
text = re.sub(r'P\{(?=[\d.]+\\(?:linewidth|textwidth)\})', 'p{', text)

# {\rm x} -> \mathrm{x}: pandoc has no \rm in mathematics
text = re.sub(r'\{\\rm\s+([^{}\\$]*)\}', r'{\\mathrm{\1}}', text)
text = re.sub(r'\{\\rm\s+([^{}$]*)\}', r'{\\mathrm{\1}}', text)

text = re.sub(r'\\newline\b\s*', '@@BR@@', text)  # turned into <br/> by post.py
def units(m):  # {\rm g\,cm^{-3}} -> \mathrm{g}\,\mathrm{cm}^{-3}
    return re.sub(r'(?<!\\)[A-Za-z]+', lambda k: '\\mathrm{%s}' % k.group(0), m.group(1))
text = re.sub(r'\{\\rm\s+((?:[^{}$]|\^\{-?\d+\})*\^\{-?\d+\}(?:[^{}$]|\^\{-?\d+\})*)\}', units, text)

# sized brackets carrying an exponent: \left...\right keeps both the same height
text = re.sub(r'\\([bB]ig)\(((?:(?!\\[bB]ig).)*?)\\\1\)\^', r'\\left(\2\\right)^', text, flags=re.S)
# a full-width note in the last row of a table becomes a paragraph under it
text = re.sub(r'\\multicolumn\{\d\}\{[^\n]*?\}\{\\footnotesize\s*([^\n]*)\}\s*(?:\\\\)?\s*\n(\s*\\end\{tabular\}\}?)',
              lambda m: m.group(2) + '\n\n' + m.group(1), text)

text = re.sub(r'\s*\\qed\b', r' $\\square$', text)
text = re.sub(r',\\rm\s+([A-Za-z]+)\}', r',\\mathrm{\1}}', text)
# ---- simple clean-ups ------------------------------------------------------
text = re.sub(r'\\texorpdfstring\{((?:[^{}]|\{[^{}]*\})*)\}\{[^{}]*\}', r'\1', text)
text = re.sub(r'\$\^\{\\dag\}\$', r'\\textsuperscript{†}', text)
text = re.sub(r'\$\^\{\\ast\}\$', r'\\textsuperscript{*}', text)
text = re.sub(r'\$\^\\dag\$', r'\\textsuperscript{†}', text)
text = re.sub(r'\$\^\\ast\$', r'\\textsuperscript{*}', text)
text = re.sub(r'\\(Needspace\*?\{[^{}]*\}|markboth\{[^{}]*\}\{[^{}]*\}|addcontentsline\{[^{}]*\}\{[^{}]*\}\{[^{}]*\})', '', text)
text = re.sub(r'\\(bigskip|medskip|smallskip|newpage|clearpage|null|vfill)\b', '', text)

text = text.replace(r'\textwidth', r'\linewidth')  # pandoc 3.1 chokes when both are mixed
def cmcols(m):
    spec = m.group(1)
    w = [float(x) for x in re.findall(r'p\{([\d.]+)cm\}', spec)]
    if not w: return m.group(0)
    tot = sum(w)
    spec = re.sub(r'p\{([\d.]+)cm\}', lambda k: 'p{%.2f\\linewidth}' % (0.96 * float(k.group(1)) / tot), spec)
    return '\\begin{tabular}{%s}' % spec
text = re.sub(r'\\begin\{tabular\}\{((?:[^{}]|\{[^{}]*\})*)\}', cmcols, text)
# adjustbox{...}{ tabular } -> tabular
while True:
    m = re.search(r'\\adjustbox\{[^{}]*\}\s*\{', text)
    if not m: break
    inner, end = group(text, m.end() - 1)
    text = text[:m.start()] + inner.strip() + text[end:]

# tcolorbox titles -> bold first line
def tcb(m):
    opts = m.group(1) or ''
    t = re.search(r'title=\{', opts)
    head = ''
    if t:
        title, _ = group(opts, t.end() - 1)
        title = title.replace(r'\bfseries', '').strip()
        head = '\\textbf{%s}\n\n' % title
    return '\\begin{tcolorbox}\n' + head
text = re.sub(r'\\begin\{tcolorbox\}(\[(?:[^\[\]]|\{[^{}]*\})*\])?', tcb, text)

# figures: png instead of pdf
text = re.sub(r'\\includegraphics\[[^\]]*\]\{figs/([\w-]+)\}', r'\\includegraphics{figs/\1.png}', text)

# ---- numbering pass --------------------------------------------------------
labels = {}          # label -> printed number
mode = 'front'
chap = None          # printed chapter number or None
c = dict(chapter=0, section=0, subsection=0, equation=0, figure=0, table=0, theorem=0)
ALPHA = 'ABCDEFG'

def chapnum():
    return {'primer': 'P%d', 'chapter': '%d'}.get(mode, '%s') % (c['chapter'] if mode != 'appendix' else ALPHA[c['chapter']-1])

def pref(n):  # number within chapter
    return '%s.%d' % (chap, n) if chap else str(n)

tok = re.compile(
    r'@@MODE (\w+)@@'
    r'|\\(chapter|section|subsection)(\*?)\{'
    r'|\\begin\{(equation|multline|align|figure|table|theorem|proposition|hypothesis)\}'
)
res, i = [], 0
current = None       # number that a following \label refers to
def take_labels(seg, num):
    for lab in re.findall(r'\\label\{([^{}]*)\}', seg):
        labels[lab] = num
    return re.sub(r'\\label\{[^{}]*\}', '', seg)
def anchors(seg):
    return ''.join('\\label{%s}' % l for l in re.findall(r'\\label\{([^{}]*)\}', seg))

while True:
    m = tok.search(text, i)
    if not m:
        res.append(text[i:]); break
    res.append(text[i:m.start()])
    if m.group(1):
        mode = m.group(1); c['chapter'] = 0
        if mode == 'back': chap = None
        i = m.end(); continue
    if m.group(2):
        kind, star = m.group(2), m.group(3)
        title, end = group(text, m.end() - 1)
        lm = re.match(r'\s*\\label\{([^{}]*)\}', text[end:])
        lab = lm.group(1) if lm else None
        if lm: end += lm.end()
        tl = re.search(r'\\label\{([^{}]*)\}', title)
        if tl: lab = tl.group(1); title = title.replace(tl.group(0), '')
        if star or mode in ('front', 'back'):
            num, shown = None, title
            if kind == 'chapter' and mode != 'front': pass  # e.g. The Vision: counters keep running
        else:
            if kind == 'chapter':
                c['chapter'] += 1
                for k in ('section', 'subsection', 'equation', 'figure', 'table', 'theorem'): c[k] = 0
                chap = num = chapnum()
                word = {'primer': 'Primer', 'chapter': 'Chapter', 'appendix': 'Appendix'}[mode]
                shown = '%s %s. %s' % (word, num, title)
            elif kind == 'section':
                c['section'] += 1; c['subsection'] = 0
                num = '%s.%d' % (chap, c['section']); shown = '%s %s' % (num, title)
            else:
                c['subsection'] += 1
                num = '%s.%d.%d' % (chap, c['section'], c['subsection']); shown = '%s %s' % (num, title)
        if lab and num: labels[lab] = num
        res.append('\\%s*{%s}%s' % (kind, shown, '\\label{%s}' % lab if lab else ''))
        i = end; continue
    env = m.group(4)
    e = text.index('\\end{%s}' % env, m.end())
    inner = text[m.end():e]
    end = e + len('\\end{%s}' % env)
    if env in ('equation', 'multline'):
        c['equation'] += 1; num = pref(c['equation'])
        anc = anchors(inner); inner = take_labels(inner, num)
        tag = '\\qquad (%s)' % num
        if '\\end{split}' in inner:
            inner = inner.replace('\\end{split}', tag + '\n\\end{split}')
        elif re.search(r'\\end\{(aligned|gathered)\}\s*$', inner):
            inner = inner.rstrip() + tag
        else:
            inner = inner.rstrip() + tag + '\n'
        if num in ('1.2', '1.4', '2.4', '4.1', '9.6', '12.2'):  # too wide for a reader's screen: number on its own line
            inner = '\\begin{gathered}' + inner.replace(tag, '') + '\\\\ ' + tag.replace('\\qquad ', '') + '\\end{gathered}'
        if env == 'multline': inner = '\\begin{gathered}' + inner + '\\end{gathered}'
        res.append('%s\\begin{equation}%s\\end{equation}' % (anc, inner))
    elif env == 'align':
        rows = re.split(r'\\\\(?:\[[^\]]*\])?', inner)
        anc, new = '', []
        for r in rows:
            if not r.strip(): new.append(r); continue
            if re.search(r'\\(nonumber|notag)\b', r):
                new.append(re.sub(r'\\(nonumber|notag)\b', '', r)); continue
            c['equation'] += 1; num = pref(c['equation'])
            anc += anchors(r); r = take_labels(r, num)
            new.append(r.rstrip() + '\\qquad (%s)\n' % num)
        res.append('%s\\begin{align}%s\\end{align}' % (anc, '\\\\'.join(new)))
    elif env in ('figure', 'table'):
        c[env] += 1; num = pref(c[env])
        inner = take_labels(inner, num) if False else inner
        for lab in re.findall(r'\\label\{([^{}]*)\}', inner): labels[lab] = num
        cm = re.search(r'\\caption\{', inner)
        word = 'Figure' if env == 'figure' else 'Table'
        if cm:
            inner = inner[:cm.end()] + '\\textbf{%s %s.} ' % (word, num) + inner[cm.end():]
        inner = re.sub(r'^\[[^\]]*\]', '', inner)
        res.append('\\begin{%s}%s\\end{%s}' % (env, inner, env))
    else:  # theorem / proposition: keep inner for further tokenising (equations inside)
        c['theorem'] += 1; num = pref(c['theorem'])
        om = re.match(r'\[([^\]]*)\]', inner)
        name = ' (%s)' % om.group(1) if om else ''
        if om: inner = inner[om.end():]
        lm = re.match(r'\s*\\label\{([^{}]*)\}', inner)
        anc = ''
        if lm:
            labels[lm.group(1)] = num; anc = '\\label{%s}' % lm.group(1); inner = inner[lm.end():]
        head = '\\begin{statement}\n%s\\textbf{%s %s}%s. ' % (anc, env.capitalize(), num, name)
        text = text[:m.start()] + head + inner.lstrip() + '\\end{statement}' + text[end:]
        i = m.start(); continue
    i = end
text = ''.join(res)

# ---- bibliography ----------------------------------------------------------
bm = re.search(r'\\begin\{thebibliography\}\{[^{}]*\}(.*?)\\end\{thebibliography\}', text, re.S)
items = re.split(r'\\bibitem\{([^{}]*)\}', bm.group(1))[1:]
bib, bl = {}, ['\\chapter*{References}\n']
for n, (key, entry) in enumerate(zip(items[0::2], items[1::2]), 1):
    bib[key] = n
    bl.append('\\noindent\\label{bib:%s}[%d] %s\n' % (key, n, entry.strip()))
text = text[:bm.start()] + '\n'.join(bl) + text[bm.end():]
text = text.replace('\\chapter*{References}\n\\chapter*{References}', '\\chapter*{References}')

missing = set()
def cite(m):
    opt, keys = m.group(1), [k.strip() for k in m.group(2).split(',')]
    outk = []
    for k in keys:
        if k in bib: outk.append('\\hyperref[bib:%s]{%d}' % (k, bib[k]))
        else: missing.add('cite:' + k); outk.append('?')
    return '[' + ', '.join(outk) + (', ' + opt if opt else '') + ']'
text = re.sub(r'\\cite(?:\[([^\]]*)\])?\{([^{}]*)\}', cite, text)

# ---- cross-references ------------------------------------------------------
def ref(m):
    kind, lab = m.group(1), m.group(2)
    if lab not in labels:
        missing.add('ref:' + lab); return '??'
    link = '\\hyperref[%s]{%s}' % (lab, labels[lab])
    return '(%s)' % link if kind == 'eqref' else link
text = re.sub(r'\\(eqref|ref)\{([^{}]*)\}', ref, text)

head = r'''\documentclass{book}
\usepackage{amsmath,amssymb,amsthm,mathtools,booktabs,graphicx,hyperref}
\newcommand{\Mpl}{M_{\text{Pl}}}
\newcommand{\Sent}{S_{\text{ent}}}
\newcommand{\Sbek}{S_{\text{Bek}}}
\begin{document}
'''
open(out, 'w', encoding='utf-8').write(head + text + '\n\\end{document}\n')
print('labels', len(labels), 'bib', len(bib), 'missing', sorted(missing))
print({k: v for k, v in labels.items() if k.startswith(('ch:', 'pr:', 'thm:')) or k == 'app:methods'})
print('last counters', c)
# every label must carry the number LaTeX printed
aux = dict(re.findall(r'\\newlabel\{([^{}]*)\}\{\{([^{}]*)\}', rd('main.aux')))
print('labels differing from main.aux:', {k: (v, aux.get(k)) for k, v in labels.items() if aux.get(k) != v})
print('bib differing:', [k for k, n in re.findall(r'\\bibcite\{([^{}]*)\}\{(\d+)\}', rd('main.aux')) if bib.get(k) != int(n)])
print('aux labels never set:', [k for k in aux if k not in labels and '@' not in k])
