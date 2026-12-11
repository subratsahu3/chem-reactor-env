# ChemSimLab (`chem-reactor-env`)

**Live 24/7 Web Lab:** https://chem-reactor-env.vercel.app

A universal virtual chemical reaction and reactor engineering environment supporting **any** type of chemical reaction: combustion, reversible equilibria, acid-base titrations, redox & ionic reactions, organic synthesis, enzymatic catalysis, heterogeneous surface catalysis, photochemical cycles, electrochemistry, and nonlinear chemical oscillators.

## Capabilities

- **Universal Formula & Equation Parser (`chemsim/parser.py`)**: 118 IUPAC elements, nested parentheses/brackets (`K4[Fe(CN)6]`), hydrates (`CuSO4·5H2O`), ionic charges (`MnO4-`, `Fe^3+`, `SO4^2-`, `e-`), phase tags (`(g)`, `(l)`, `(s)`, `(aq)`), and abstract mechanistic symbols (`A -> B`, `E + S <=> ES`).
- **Exact Rational Stoichiometry & Charge Balancer (`chemsim/balancer.py`)**: Exact `fractions.Fraction` Reduced Row Echelon Form (RREF) nullspace solver with atom-by-atom and net-charge conservation proofs.
- **Thermodynamics & Equilibrium Engine (`chemsim/thermo.py`, `chemsim/thermo_db.py`)**: Standard $\Delta_f H^\circ$, $\Delta_f G^\circ$, $S^\circ$, $C_p^\circ$ database + empirical estimator for novel species, Kirchhoff/Van't Hoff $T$-corrections, $K_{eq}(T)$, reaction quotient $Q$, Nernst $E_{cell}$, and Le Chatelier diagnostics.
- **Stiff Multi-Physics Kinetics & Reactor Engine (`chemsim/kinetics.py`)**:
  - **Rate laws**: Mass-action (Arrhenius / Modified Arrhenius), Eyring Transition State Theory, Michaelis-Menten (with competitive inhibition & thermal denaturation), Langmuir-Hinshelwood surface catalysis, Photochemical, and Butler-Volmer Electrochemistry.
  - **Reactor modes**: `batch_isothermal`, `batch_adiabatic`, `batch_jacketed`, `cstr`, `pfr`, `semi_batch`.
  - **Solver**: Pure-Python adaptive L-stable Rosenbrock-2 (`ROS2`) stiff ODE solver with mass-balance verification and runaway safety audit.
- **Interactive Virtual Lab Web UI (`chemsim/api.py`, `chemsim/static/`)** & **CLI (`chemsim/cli.py`)**.

## Quick Start

```powershell
cd D:\Subrat\chem-reactor-env
python -m pytest
python -m chemsim presets
python -m chemsim balance "Cr2O7^2-(aq) + Fe^2+(aq) + H+(aq) -> Cr^3+(aq) + Fe^3+(aq) + H2O(l)"
python -m chemsim thermo "N2(g) + 3 H2(g) <=> 2 NH3(g)" --T 723 --P 200
python -m chemsim simulate --preset haber_bosch
python -m chemsim serve --port 8000
```
