# Changelog

All notable changes to `chem-reactor-env` (ChemSimLab) will be documented in this file.

## [0.1.1] - 2026-12-11

### Fixed
- Added `httpx` and `httpx2` to `[project.optional-dependencies] dev` so FastAPI `TestClient` tests run cleanly in fresh CI environments.

## [0.1.0] - 2026-12-11

### Added
- **Universal Formula & Equation Parser (`chemsim/parser.py`)**: 118 IUPAC elements, nested complexes, hydrates, ionic charges, phase tags, and abstract kinetic species.
- **Exact Stoichiometry & Charge Balancer (`chemsim/balancer.py`)**: Exact `fractions.Fraction` RREF nullspace solver with atom and charge conservation verification.
- **Thermodynamics Engine (`chemsim/thermo_db.py`, `chemsim/thermo.py`)**: Standard thermochemical database, empirical estimator fallback, Kirchhoff/Van't Hoff $T$-corrections, $K_{eq}(T)$, Nernst $E_{cell}$, and Le Chatelier analysis.
- **Stiff Multi-Physics Kinetics & Reactor Engine (`chemsim/kinetics.py`)**: Adaptive L-stable Rosenbrock-2 (`ROS2`) ODE solver, 6 rate laws (`mass_action`, `eyring`, `michaelis_menten`, `langmuir_hinshelwood`, `photochemical`, `electrochemical`), 6 reactor modes (`batch_isothermal`, `batch_adiabatic`, `batch_jacketed`, `cstr`, `pfr`, `semi_batch`), parameter sweep engine, and thermal/pressure safety audit.
- **Interactive Virtual Lab Web UI, FastAPI Backend, CLI & 11 Presets** (`chemsim/api.py`, `chemsim/cli.py`, `chemsim/presets.py`, `chemsim/static/`).
- **Test Suite (`tests/`)**: 18 unit & integration tests covering parser, balancer, thermodynamics, kinetics, reactors, API, and CLI.
