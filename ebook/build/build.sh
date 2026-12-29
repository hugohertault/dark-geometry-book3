#!/bin/bash
# Usage: build.sh  (sources in $BK, scripts in $S, EpubCheck jar in $EC)
set -e
BK=${BK:-../../book}; S=${S:-.}; W=${W:-/tmp/eb3}; EC=${EC:-/tmp/ec/epubcheck-5.1.0/epubcheck.jar}
python3 -I $S/prep.py $BK $W/flat.tex
pandoc $W/flat.tex -f latex -t epub3 --mathml --toc --toc-depth=2 --top-level-division=chapter --split-level=1 --css $S/book.css --metadata-file $S/meta.yaml -o $W/raw.epub
python3 -I $S/post.py $W/raw.epub $W/book3.epub $W/x
java -jar $EC $W/book3.epub > $W/check.txt 2>&1 || true
cut -c1-250 $W/check.txt | grep -oE '^(ERROR|WARNING|FATAL)\([A-Z0-9-]+\)' | sort | uniq -c || true
tail -3 $W/check.txt
