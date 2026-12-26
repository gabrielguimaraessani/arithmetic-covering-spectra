PYTHON ?= python3
.PHONY: check reproduce
check:
	sha256sum -c SHA256SUMS
	$(PYTHON) -B experiments/exact_338.py

reproduce:
	$(PYTHON) -B experiments/verify.py
