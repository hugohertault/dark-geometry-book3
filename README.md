# Dark Geometry, Book Three: Quantum Geometry

This repository holds the fourth volume of the **Dark Geometry** series by Hugo Hertault: *Quantum Geometry. The Clock and Quantum Gravity*.

General relativity has no preferred time, and every programme that produces concrete results in quantum gravity puts one back, often a field of dust or a preferred foliation. The dark clock of the series is such a field: a scalar with a unit gradient, $g^{\mu\nu}\partial_\mu\varphi\,\partial_\nu\varphi=-1$, whose dust behaves as cold dark matter and whose potential behaves as dark energy. The book asks what becomes of it in quantum gravity. It follows the clock through the conformal factor problem, unimodular gravity, the quantisation of volume of Chamseddine, Connes and Mukhanov, causal sets, measures on $\Lambda$, tensor networks, the algebra of de Sitter space, holographic bounds, black hole interiors and horizons, the information problem, the times of canonical gravity and dimensional reduction.

The clock turns out to be the time that several programmes already use and the observer that the static patch of de Sitter space needs. Inside a black hole its slices keep a constant volume. Across every null surface it carries a volume equal to the area of the cut per unit of its time, which is a theorem. It fixes no scale: the fluctuating $\Lambda$ of causal sets, holographic dark energy and the clock's own time as a cutoff all fail against the data.

The series rests on one theorem of *Book One*, the trace identity, and on two conjectures: the stationarity principle and the monotonic growth of the trace ratio. This volume adds two hypotheses of its own on the counting of units of volume across horizons. It separates what is computed from what is guessed:

* `*` marks a numerical coincidence, kept because it is suggestive, not because it is derived;
* `†` marks a result of this book that was not found in the literature, a conjecture or a hypothesis; the text says which.

The book does not construct a theory of quantum gravity. It does not derive the cosmological constant, the factor 1/4 of horizon entropy or the dimension of spacetime, it does not show that time is discrete, and it does not solve the caustic problem of the clock. It says so.

## Contents

| Path | What it is |
|---|---|
| `Dark_Geometry_Book3.pdf` | The compiled book (6 × 9 in, colour, 157 pages) |
| `book/main.tex` | LaTeX master file |
| `book/*.tex` | Front matter, fourteen chapters in six parts, the epilogue, the appendix and the bibliography |
| `book/derivations/` | Python scripts that check the algebra (SymPy) and redo the numbers quoted in the text; the appendix of the book lists them chapter by chapter |
| `book/derivations/likelihood/` | The likelihood used by the fits (DESI DR2 BAO, Pantheon+, CMB distance priors) |
| `book/derivations/stored_fits/`, `book/derivations/*.json` | Stored results of the longer fits, read by the scripts |
| `cover/` | KDP paperback full cover (LaTeX and PDF), Kindle front cover (JPEG), back-cover text and Zenodo description |

## Building the book

```sh
cd book
pdflatex main && pdflatex main && pdflatex main
```

The bibliography is written by hand (`thebibliography`), so no BibTeX run is needed. A standard TeX Live installation is enough.

## Running the checks

```sh
pip install numpy scipy sympy mpmath
cd book/derivations
sh fetch_data.sh                 # public DESI DR2 and Pantheon+ files, needed by the fits only
python3 b3_ch10_horizon_flux.py  # and the other b3_*.py scripts
```

Each script prints the quantities quoted in its chapter and marks each check `PASS` or `FAIL`. The scripts of Chapters 4, 5, 8 and 14 that fit or re-read the cosmological data need the files downloaded by `fetch_data.sh`; the others need nothing. The fits take a few minutes.

The chapters on the flux of volume and on the pairs of degrees follow three papers of the series, which contain the proofs and their own checks:

* *Volume flux across null hypersurfaces and a counting model for horizon entropy* ([doi:10.5281/zenodo.25091129](https://doi.org/10.5281/zenodo.25091129));
* *Every positive integer is a volume: small volumes and negative degrees in the volume quantisation of Chamseddine, Connes and Mukhanov* ([doi:10.5281/zenodo.25094021](https://doi.org/10.5281/zenodo.25094021));
* *Coprime pairs of topological degrees: the density 6/π² without decorrelation* ([doi:10.5281/zenodo.25092929](https://doi.org/10.5281/zenodo.25092929)).

The likelihood and the fits of the fluctuating $\Lambda$ are those of *The dark clock* ([doi:10.5281/zenodo.24877864](https://doi.org/10.5281/zenodo.24877864)).

## Links

* Author: [github.com/hugohertault](https://github.com/hugohertault)
* The Dark Geometry series on Zenodo: [zenodo.org/communities/dark_geometry](https://zenodo.org/communities/dark_geometry)

## Licence

Text, LaTeX sources, cover and scripts: [MIT License](LICENSE).

© Hugo Hertault, 2026.
