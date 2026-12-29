#!/usr/bin/env python3
"""Post-process the pandoc EPUB: drop invalid attributes, repack. Usage: post.py in.epub out.epub workdir"""
import sys, os, re, glob, zipfile, shutil
src, dst, wd = sys.argv[1:4]
shutil.rmtree(wd, ignore_errors=True); os.makedirs(wd)
zipfile.ZipFile(src).extractall(wd)
for f in glob.glob(os.path.join(wd, 'EPUB/text/*.xhtml')):
    s = open(f, encoding='utf-8').read()
    s = re.sub(r'(<span id="[^"]*") label="[^"]*"', r'\1', s)
    s = re.sub(r'(<(?!mstyle|math)\w+[^>]*?) displaystyle="(?:true|false)"', r'\1', s)
    s = re.sub(r'<annotation [^>]*>.*?</annotation>', '', s, flags=re.S)
    s = s.replace('<semantics>', '').replace('</semantics>', '')
    s = re.sub(r' data-reference(-type)?="[^"]*"', '', s)
    # upright words (ent, tot, BH...) as one identifier, not letter by letter
    s = re.sub(r'(?:<mi mathvariant="normal">[A-Za-z]</mi>){2,}',
               lambda m: '<mi>' + ''.join(re.findall(r'>([A-Za-z])<', m.group(0))) + '</mi>', s)
    s = s.replace('@@BR@@', '<br/>')
    # spacing accents and sizes with units, as MathML Core readers expect
    for x, y in (('\u0307', '\u02d9'), ('\u0308', '\u00a8'), ('\u0302', '^'), ('\u0303', '~')):
        s = s.replace('<mo accent="true">%s</mo>' % x, '<mo accent="true" stretchy="false">%s</mo>' % y)
    s = re.sub(r'minsize="([\d.]+)" maxsize="[\d.]+" stretchy="false"', r'minsize="\1em" maxsize="\1em" stretchy="true"', s)
    open(f, 'w', encoding='utf-8').write(s)
nav = os.path.join(wd, 'EPUB/nav.xhtml')
s = open(nav, encoding='utf-8').read()
s = re.sub(r'<annotation [^>]*>.*?</annotation>', '', s, flags=re.S)
s = re.sub(r'<math[^>]*>(.*?)</math>', lambda m: re.sub(r'<[^>]+>', '', m.group(1)), s, flags=re.S)
open(nav, 'w', encoding='utf-8').write(s)
with zipfile.ZipFile(dst, 'w') as z:
    z.write(os.path.join(wd, 'mimetype'), 'mimetype', compress_type=zipfile.ZIP_STORED)
    for root, _, files in os.walk(wd):
        for n in sorted(files):
            p = os.path.join(root, n); a = os.path.relpath(p, wd)
            if a != 'mimetype': z.write(p, a, compress_type=zipfile.ZIP_DEFLATED)
