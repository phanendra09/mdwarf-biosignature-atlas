.PHONY: install fetch build report test lint all clean

install:
	python -m pip install -e .[dev]

fetch:
	python scripts/fetch_exoplanet_targets.py
	python scripts/fetch_gaia_dr3_hosts.py
	python scripts/fetch_galex_uv_hosts.py
	python scripts/fetch_tess_activity.py --limit 25 --min-planet-followup-score 4
	python scripts/fetch_tess_activity.py --limit 25 --min-planet-followup-score 4 --retry-errors
	python scripts/fetch_gaia_neighbors.py
	python scripts/refresh_local_provenance.py

build:
	python scripts/build_risk_atlas.py
	python scripts/export_shortlists.py
	python scripts/run_threshold_sensitivity.py

report:
	python scripts/make_report_assets.py

test:
	python -m pytest tests/ -v

lint:
	python -m ruff check src/ tests/ scripts/

all: install fetch build report test
