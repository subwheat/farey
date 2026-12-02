# Farey Crossings under Dyadic Zoom

**Diophantine Bounds and Finite-Horizon Viability**

Companion code, data, finite certificates and figures for the manuscript [paper/main.pdf](paper/main.pdf). The study uses an Eisenstein-height cutoff in the Farey sector, rational spacing on the line, and finite-horizon steering of shrinking windows. In the disk, budgets and costs are reduced by sqrt(3); the line uses the real-coordinate budget b = Mh. Closed half-windows include the axis.

## Quick start

Python 3.11+ and GNU Make are recommended (the release was tested with Python 3.13; Python 3.11+ is required for the pinned plotting dependencies). The numerical verifiers use only the standard library. The independent exhaustive 1D denominator sweep additionally uses a C++ compiler (`g++`); without it, verification falls back to checking the archived sweep records and marks that step `ARCHIVE ONLY`. For figures, install the pinned Python dependencies in a virtual environment. For the paper, install pdfLaTeX, latexmk and standard TeX Live packages (including Latin Modern, AMS, booktabs, longtable, tabularx, microtype, hyperref, graphicx).

```sh
python3 -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
make verify
make figures
make paper
make paper-journal
```

`make verify` replays the finite numerical certificates in disposable directories, checks data SHA-256 digests, independently enumerates the key geometric witnesses, and compares displayed numerical rows with the reference records. It is not a formal proof-assistant verification of the analytic theorems. See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for what is actually replayed, and `audit/out/verification.json` for the latest run. `make full-replay` additionally runs regeneration of the controller searches and slower checks; it can be substantially slower and is not required for the finite certificates. `make clean` removes generated outputs; rerun the corresponding targets to restore them.

The audit's group-specific entry points are `python src/static_seams.py`, `python src/line_controls.py`, `python src/active_lamp.py`, `python src/lookahead_laser.py`, `python src/continuum_cert.py`, and `python src/coupled_cert.py`. To preserve previously checked implementations, these delegate to the audit runner, which stages the original dependency modules in `src/archive/`. `src/intervals.py` exposes the original outward rational interval primitives at scale 10^80; the archived checkers use their own archived copies of those primitives. The original source filenames and algorithms are intentionally retained. They are not all refactored into a single new library.

`data/` contains reference records; it is not modified by the audit. Only matched laser runs are used for the laser comparison. In the original mixed observation file, only the deep-lamp cohort is retained. The original historical simulator modules may still contain functions for other runs, but those unpaired results are neither used in the paper nor replayed by the default audit. `figures/out/` contains vector PDF files and PNG previews. `paper/main.tex` preserves the approved mathematical text and includes the seven PDFs. `make paper-journal` builds a separate, standalone source directory and a TeX-plus-figures submission archive (`paper/submission.tar.gz`); it is a generic article bundle, not a journal-specific class or a guarantee of arXiv acceptance.

## Publication checklist

This is a local repository, not a public deposit. The manuscript and `CITATION.cff` identify Julien Tournier; affiliation and ORCID remain to be supplied. Confirm licensing and the author list, publish the repository, add the public repository URL and Zenodo DOI when assigned, and choose the journal/arXiv license and formatting requirements. No DOI or publication status is invented. Code is MIT; data and figures are CC BY 4.0 (see [LICENSE](LICENSE)).
