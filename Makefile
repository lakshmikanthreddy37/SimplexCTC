PYTHON ?= python3
export PYTHONPATH := src

.PHONY: help verify smoke reproduce checksums clean

help:
	@echo "SimplexCTC reviewer targets:"
	@echo "  make verify     - fast (<30 s) U1-U8 + CSV + figure + checksum verification"
	@echo "  make smoke      - fast artifact reproduction subset"
	@echo "  make reproduce  - full deterministic artifact reproduction"
	@echo "  make checksums  - regenerate SHA256SUMS.txt"
	@echo "  make clean      - remove generated reproduction output and caches"

verify:
	$(PYTHON) tests/test_reviewer_repro.py

smoke:
	$(PYTHON) -m simplexctc.reproduce --smoke

reproduce:
	$(PYTHON) -m simplexctc.reproduce --out-dir results/reproduced

checksums:
	$(PYTHON) -m simplexctc.checksums --root .

clean:
	rm -rf results/reproduced .pytest_cache
	find . -type d -name __pycache__ -prune -exec rm -rf {} +
