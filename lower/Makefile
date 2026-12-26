PYTHON ?= python3
.PHONY: check reproduce
check:
	sha256sum -c SHA256SUMS
	$(PYTHON) -B verify_release.py
	$(PYTHON) -B support/gap_cert.py

reproduce:
	$(PYTHON) -B reproduce.py
