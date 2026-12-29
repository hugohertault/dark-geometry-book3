# Dark Geometry, Book Three: Quantum Geometry

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25734257.svg)](https://doi.org/10.5281/zenodo.25734257)

This repository holds the fourth volume of the **Dark Geometry** series by Hugo Hertault: *Quantum Geometry. The Clock and Quantum Gravity*.

A scalar field with a unit timelike gradient defines a local clock. The book compares its dust action with other choices of time in quantum gravity, tests selected cosmological histories against distance data, and derives a local volume flux through a smooth null surface: per unit clock time, the volume crossing a cut equals its area times the speed of light. A separate counting proposal relates this flux to horizon entropy. It needs a choice of elementary volume, an entropy per crossing and an interval. The arithmetic agreement with the density of coprime pairs depends on those inputs. Neither a discrete time nor the coefficient of the area law is derived.

The series rests on one theorem of *Book One*, the trace identity, and on two conjectures, stationarity and monotonicity. This volume adds two hypotheses of its own on the counting of units of volume across horizons, and keeps them apart from the geometry:

* `*` marks a numerical coincidence, kept because it is suggestive, not because it is derived;
* `†` marks a calculation, an interpretation or a hypothesis developed in this volume; the text says which.

## Contents

| Path | What it is |
|---|---|
| `Dark_Geometry_Book3.pdf` | The compiled book (6 × 9 in, colour, 142 pages) |
| `book/main.tex` | LaTeX master file |
| `book/*.tex` | Front matter, fourteen chapters in six parts, the epilogue, the appendix and the bibliography |
| `book/derivations/` | Python scripts that check selected arguments and numerical examples; the appendix of the book lists them chapter by chapter |
| `book/derivations/likelihood/` | The distance likelihood used by the fits (DESI DR2 BAO, Pantheon+, compressed CMB distance priors) |
| `book/derivations/stored_fits/`, `book/derivations/*.json` | Stored summaries of the stochastic scans of the series and results of the five longer calculations |
| `cover/` | KDP paperback full cover (LaTeX and PDF), Kindle front cover (JPEG), back-cover text and Zenodo description |
| `kdp/` | Paperback files for black-and-white printing on white paper: greyscale interior and full cover with the matching spine |
| `ebook/` | EPUB edition with MathML equations, Kindle cover and the scripts in `ebook/build/` that produce the EPUB from the LaTeX sources (pandoc) |

## Building the book

```sh
cd book
pdflatex main && pdflatex main && pdflatex main
```

The bibliography is written by hand (`thebibliography`), so no BibTeX run is needed. A standard TeX Live installation is enough.

## Running the checks

```sh
pip install -r requirements.txt
cd book/derivations
python3 b3_ch10_horizon_flux.py  # and the other b3_*.py scripts
```

Each script prints the quantities quoted in its chapter and marks each check `PASS` or `FAIL`. Twenty-one scripts need nothing else. The five longer calculations (`b3_ch4_trace_diffusion.py`, `b3_ch5_diamond_measure.py`, `b3_ch5_negative_lambda.py`, `b3_ch8_holographic.py`, `b3_ch8_clock_cutoff.py`) need the public data:

```sh
sh fetch_data.sh   # DESI DR2 and Pantheon+ files, checked against data.sha256
```

An existing directory holding the four data files can be passed through the environment variable `B3_DATA`. The public data are not part of this repository and remain subject to the terms of their providers. The fits use a distance likelihood with compressed CMB priors and a fixed physical baryon density; it is not a full CMB fit. The stored summaries of the stochastic scans are read, not regenerated.

## Papers of the series used in this volume

* *Volume flux across null hypersurfaces and a counting model for horizon entropy* ([doi:10.5281/zenodo.25091129](https://doi.org/10.5281/zenodo.25091129));
* *Every positive integer is a volume: small volumes and negative degrees in the volume quantisation of Chamseddine, Connes and Mukhanov* ([doi:10.5281/zenodo.25094021](https://doi.org/10.5281/zenodo.25094021));
* *Coprime pairs of topological degrees: the density 6/π² without decorrelation* ([doi:10.5281/zenodo.25092929](https://doi.org/10.5281/zenodo.25092929));
* *The dark clock* ([doi:10.5281/zenodo.24877864](https://doi.org/10.5281/zenodo.24877864)), for the likelihood and the stochastic scans.

## Links

* This book on Zenodo: [doi:10.5281/zenodo.25734257](https://doi.org/10.5281/zenodo.25734257)
* Paperback edition: ISBN 9798158375958
* Author: [github.com/hugohertault](https://github.com/hugohertault)
* The Dark Geometry series on Zenodo: [zenodo.org/communities/dark_geometry](https://zenodo.org/communities/dark_geometry)

## Licence

Text, LaTeX sources, cover and scripts: [MIT License](LICENSE).

© Hugo Hertault, 2026.
