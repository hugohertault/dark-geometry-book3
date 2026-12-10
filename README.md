# Dark Geometry, Book Three: Quantum Geometry

This repository holds the fourth volume of the **Dark Geometry** series by Hugo Hertault: *Quantum Geometry. The Clock and Quantum Gravity*.

General relativity has no preferred time, and the Wheeler–DeWitt equation has none at all; every programme that quantises gravity puts one back. Book Zero made the conformal mode of the metric into a dark clock, a scalar with unit-norm gradient whose dust behaves as cold dark matter and whose potential as dark energy. Book One proposed the trace law on causal diamonds; Book Two asked what matter puts into it. This book asks what becomes of the clock in quantum gravity: the conformal factor problem, unimodular gravity, quanta of geometry, causal sets, measures on Λ, tensor networks, the algebra of de Sitter space, holographic bounds, black hole interiors, the chronon of the clock, the information problem, the times of canonical gravity and dimensional reduction. It separates what is computed from what is guessed:

* `†` marks a new result of this book or a conjecture (the text says which);
* `*` marks a numerical coincidence, kept because it is suggestive, not because it is derived.

The clock turns out to be the time of several programmes (canonical dust, Husain–Pawłowski, CDT, projectable Hořava), the observer whose positive energy gives de Sitter space a state of maximal entropy, and, inside black holes, a slicing with constant interior volume that ends with an area law under a limiting curvature. At every Kerr–Newman or de Sitter horizon the clock carries a volume equal to the area per unit time, which reduces the factor 1/4 of horizon entropy to one clock time quantum, the *chronon of the clock* τ\* = π²/3 Planck times (Chapter 10), conjecturally supplied by the density 6/π² of coprime pairs of degrees in the Chamseddine–Connes–Mukhanov construction. It fixes no scale: Sorkin's fluctuating Λ, holographic dark energy and the clock's own time as a cutoff fail against DESI DR2, Pantheon+ and the CMB. Claims of the previous version of this volume (the axiom, the "Hertault network", the dimensional selection theorem) are withdrawn.

## Contents

| Path | What it is |
|---|---|
| `Dark_Geometry_Book3.pdf` | The compiled book (6 × 9 in, colour, 147 pages) |
| `book/main.tex` | LaTeX master file |
| `book/*.tex` | Front matter, thirteen chapters in six parts, the epilogue, one appendix and the bibliography |
| `book/derivations/` | Python scripts that check the algebra (SymPy) and redo the numbers quoted in the text; the appendix of the book lists them chapter by chapter; `.json` files store the results of the longer runs |
| `book/derivations/likelihood/` | The DESI DR2 + Pantheon+ + CMB distance-prior likelihood used by the fits of Chapters 4 and 8 |
| `article/` | Stand-alone paper *A clock-flux identity for null hypersurfaces and a single time quantum for horizon entropy* (LaTeX, PDF) and its check script `clock_flux_checks.py` |
| `cover/` | KDP paperback full cover (LaTeX and PDF), Kindle front cover (JPEG), back-cover text and Zenodo description |

## Building the book

```sh
cd book
pdflatex main && pdflatex main && pdflatex main
```

The bibliography is written by hand (`thebibliography`), so no BibTeX run is needed.

## Running the checks

```sh
pip install numpy scipy sympy pandas
cd book/derivations
./fetch_data.sh                      # DESI DR2 BAO and Pantheon+ into data/
for f in b3_ch*.py; do python3 -I "$f"; done
```

Each script prints the quantities quoted in its chapter and marks each check `PASS` or `FAIL`; all pass. The fits (`b3_ch4_trace_diffusion.py`, `b3_ch8_clock_cutoff.py`) take several minutes. One part of `b3_ch4_sorkin_checks.py` re-reads result files of earlier project runs (set `B3_PROJECT` to their location); without them that part stops with a missing-file error, the other checks having already printed.

## Links

* Author: [github.com/hugohertault](https://github.com/hugohertault)
* The Dark Geometry series on Zenodo: [zenodo.org/communities/dark-geometry](https://zenodo.org/communities/dark-geometry)

## Licence

Text, figures, LaTeX sources and scripts: [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). See `LICENSE`.

© Hugo Hertault, 2026.
