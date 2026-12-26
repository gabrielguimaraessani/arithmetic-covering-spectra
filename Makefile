PYTHON ?= python3
LATEX ?= pdflatex
NAME := arithmetic-covering-spectra
.PHONY: check hashes reproduce paper joint

check: hashes
	$(MAKE) -C lower check
	$(MAKE) -C upper check
	$(MAKE) joint

hashes:
	sha256sum -c SHA256SUMS

reproduce:
	$(MAKE) -C upper reproduce
	$(MAKE) -C lower reproduce
	$(MAKE) joint

joint:
	$(PYTHON) -B combined/strict_checks.py
	$(PYTHON) -B combined/ratio_separation.py
	$(PYTHON) -B combined/limit_intervals.py --check
	$(PYTHON) -B combined/joint_plot.py --check
	$(PYTHON) -B combined/check_paper.py

paper:
	mkdir -p build
	@for n in 1 2 3; do \
	  $(LATEX) -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build $(NAME).tex >build/pass-$$n.log || \
	   { tail -48 build/pass-$$n.log; exit 1; }; \
	done
	@echo "Rebuilt build/$(NAME).pdf"
