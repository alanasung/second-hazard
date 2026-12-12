PY = .venv/bin/python

.PHONY: setup test lint results check data
setup:
	python3 -m venv .venv
	$(PY) -m pip install -q -r requirements.txt

test:
	$(PY) -m pytest -q

lint:
	$(PY) -m ruff check second_hazard tests

results:  ## rewrite results/ and README.md
	$(PY) -m second_hazard.run

check:  ## recompute everything and compare with the committed results
	$(PY) -m second_hazard.run --check

data:  ## re-download both USGS tables, verify checksums, rebuild data/derived
	$(PY) -m second_hazard.data
