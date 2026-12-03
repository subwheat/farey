# Farey Crossings under Dyadic Zoom

**Diophantine Bounds and Finite-Horizon Viability**

Companion code, data, finite certificates and figures for the manuscript [paper/main.pdf](paper/main.pdf). The study uses an Eisenstein-height cutoff in the Farey sector, rational spacing on the line, and finite-horizon steering of shrinking windows. In the disk, budgets and costs are reduced by sqrt(3); the line uses the real-coordinate budget b = Mh. Closed half-windows include the axis.

## Quick start

Python 3.12 or later and GNU Make are required (the release was tested with Python 3.13). Python 3.12 changed the summation of floats in `sum()`; under Python 3.11 or earlier the passive-baseline and active-lamp simulation checks differ from the reference records in the last one or two digits of some floating-point summaries (correlations, Khinchin means), so `make verify` reports two FAIL groups. With 3.12-style compensated summation both match the reference records exactly. The numerical verifiers use only the standard library. The independent exhaustive 1D denominator sweep additionally uses a C++ compiler (`g++`); without it, verification falls back to checking the archived sweep records and marks that step `ARCHIVE ONLY`. For figures, install the pinned Python dependencies in a virtual environment. For the paper, install pdfLaTeX, latexmk and standard TeX Live packages (including Latin Modern, AMS, booktabs, longtable, tabularx, microtype, hyperref, graphicx).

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

## Citation and licence

Julien Tournier, *Farey Crossings under Dyadic Zoom: Diophantine Bounds and Finite-Horizon Viability*, version 1.0.2, December 2026. Repository: <https://github.com/subwheat/farey>. Archived on Zenodo, concept DOI [10.5281/zenodo.24752805](https://doi.org/10.5281/zenodo.24752805) (resolves to the latest version). See [CITATION.cff](CITATION.cff).

Version 1.0.1 publishes the full manuscript (Sections 1–6 and Appendix A) together with the original v0.1.1 certificate bundle (commit `5fac86d`). It supersedes v1.0.0, which contained only a draft of Sections 1–3. Version 1.0.2 answers an external review: it cites Dani's correspondence, presents the matched line controls (Table 4) as an illustration fixed in advance by the spacing bounds, and states the limited meaning of "certified". No numerical result changed. Code is MIT; data and figures are CC BY 4.0 (see [LICENSE](LICENSE)). No journal publication status is claimed.
