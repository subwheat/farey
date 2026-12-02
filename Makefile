PYTHON ?= python3
LATEXMK ?= latexmk
JOBS ?= 2
.PHONY: verify figures paper paper-journal full-replay clean
verify:
	$(PYTHON) audit/verify_all.py --jobs $(JOBS)
figures:
	$(PYTHON) figures/make_all_figures.py
paper: figures
	cd paper && $(LATEXMK) -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex
	$(PYTHON) audit/check_latex.py paper/build/main.log
	cp paper/build/main.pdf paper/main.pdf
paper-journal: paper
	mkdir -p paper/journal/figures
	cp paper/main.tex paper/journal/main.tex
	cp figures/out/*.pdf paper/journal/figures/
	cd paper/journal && $(LATEXMK) -pdf -interaction=nonstopmode -halt-on-error main.tex
	$(PYTHON) audit/check_latex.py paper/journal/main.log
	tar -czf paper/submission.tar.gz -C paper/journal main.tex figures
full-replay:
	$(PYTHON) audit/verify_all.py --jobs $(JOBS) --full
clean:
	rm -rf audit/out paper/build paper/journal paper/main.pdf paper/submission.tar.gz
	rm -f figures/out/*.pdf figures/out/*.png
	find . -type d -name __pycache__ -prune -exec rm -rf {} +
