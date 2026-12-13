# Regular polygons minimize the entropy of random cuts for sufficiently many vertices

Preprint • 13 December 2026

[Read the paper](output/pdf/regular_polygons.pdf) · [LaTeX source](regular_polygons.tex) · [Published table data](data/table.csv) · [Data dictionary](data/README.md)

The paper studies the integrated binary entropy of cuts through a convex polygon. Theorem 1 concerns polygons with sufficiently many allowed vertices at fixed perimeter. The threshold is unspecified. Theorem 3 gives the sharp limiting coefficient near the disk for sampling by uniform outer normals. Its sharpness for the optimized law is left open.

This preprint discloses AI assistance. The analytical proofs await independent expert review. All numerical examples are generated deterministically and serve as checks.

## Reproduce the results

The numerical checks use Python and mpmath. The reference environment was CPython 3.11.5 and mpmath 1.3.0. No external datasets or network calls are needed once dependencies are installed. Run from this directory after extracting the archive.

```sh
python -m pip install -r requirements.txt
python -B verify.py
python -B build.py
```

- **verify.py** first checks SHA256SUMS.txt against all distributed files except the manifest. Run this before rebuilding the PDF, whose timestamp and binary representation can change. It independently aggregates the exported line masses, checks vertex and cut probabilities, repeats the numerical experiments in a temporary directory, compares the CSV files byte for byte and validates Table 1 against the TeX source.
- **experiments.py** can also write a fresh dataset. Run `python -B experiments.py --out recomputed` and inspect the new directory and printed diagnostics. Run with assertions enabled.
- **build.py** makes three pdfLaTeX passes with shell escape disabled. It checks the final log and writes `output/pdf/regular_polygons.pdf`. The reference build used MiKTeX 25.12 with geometry, amsmath, amsthm, booktabs, newtxtext, newtxmath, microtype, fancyhdr, xcolor and hyperref. The bibliography and table are embedded in the single TeX file. No BibTeX run or Python calculations are required to compile it directly.

The data archive covers every numerical example reported in this paper. It contains no personal data or third-party source files.
