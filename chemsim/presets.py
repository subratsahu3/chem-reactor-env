"""Curated library of 11 chemical reaction presets across all major branches of chemistry."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Dict, List

from chemsim.kinetics import ReactionStep, ReactorConfig


@dataclass(frozen=True)
class ReactionPreset:
    id: str
    title: str
    category: str
    description: str
    learning_note: str
    config: ReactorConfig

    def to_dict(self) -> Dict[str, object]:
        cfg_dict = asdict(self.config)
        return {
            "id": self.id,
            "title": self.title,
            "category": self.category,
            "description": self.description,
            "learning_note": self.learning_note,
            "config": cfg_dict,
        }


PRESETS: List[ReactionPreset] = [
    ReactionPreset(
        id="haber_bosch",
        title="Haber-Bosch Ammonia Synthesis",
        category="Industrial & Equilibrium",
        description="High-pressure catalytic synthesis N2(g) + 3 H2(g) <=> 2 NH3(g) over an Fe-based catalyst.",
        learning_note="Classic Le Chatelier trade-off: exothermic reaction favors low T thermodynamically, but high T (723 K) and catalyst are needed for kinetics, compensated by 200 bar pressure.",
        config=ReactorConfig(
            reactions=[
                ReactionStep(
                    equation="N2(g) + 3 H2(g) <=> 2 NH3(g)",
                    rate_law="mass_action",
                    pre_exp_a=1.2e4,
                    ea_kj=70.0,
                    catalyst_species="Fe(s)",
                    catalyst_ea_drop_kj=12.0,
                )
            ],
            initial_concentrations={"N2(g)": 0.83, "H2(g)": 2.50, "NH3(g)": 0.0, "Fe(s)": 0.1},
            reactor_type="batch_isothermal",
            temperature_k=723.15,
            pressure_bar=200.0,
            volume_l=1.0,
            t_end_s=30.0,
            n_points=180,
        ),
    ),
    ReactionPreset(
        id="acid_base_titration",
        title="Acetic Acid + Hydroxide Neutralization (Semi-Batch)",
        category="Acid-Base & Aqueous",
        description="Semi-batch titration of CH3COOH(aq) with continuous NaOH (OH-) feed tracking pH evolution.",
        learning_note="Watch the buffer region near pH 4.76 followed by a sharp equivalence-point pH jump as OH-(aq) neutralizes CH3COOH(aq).",
        config=ReactorConfig(
            reactions=[
                ReactionStep(
                    equation="CH3COOH(aq) + OH-(aq) <=> CH3COO-(aq) + H2O(l)",
                    rate_law="mass_action",
                    pre_exp_a=5.0e3,
                    ea_kj=15.0,
                ),
                ReactionStep(
                    equation="CH3COOH(aq) <=> H+(aq) + CH3COO-(aq)",
                    rate_law="mass_action",
                    pre_exp_a=1.0e2,
                    ea_kj=10.0,
                    reverse_a=5.6e6,
                    reverse_ea_kj=10.0,
                ),
            ],
            initial_concentrations={
                "CH3COOH(aq)": 0.50,
                "OH-(aq)": 0.0,
                "CH3COO-(aq)": 0.003,
                "H+(aq)": 0.003,
                "H2O(l)": 55.5,
            },
            reactor_type="semi_batch",
            temperature_k=298.15,
            pressure_bar=1.0,
            volume_l=1.0,
            t_end_s=100.0,
            n_points=200,
            feed_rate_l_s=0.01,
            feed_concentrations={"OH-(aq)": 0.80, "H2O(l)": 55.5},
        ),
    ),
    ReactionPreset(
        id="permanganate_redox",
        title="Permanganate–Iron(II) Redox Reaction",
        category="Redox & Inorganic",
        description="Purple MnO4-(aq) oxidizes pale green Fe^2+(aq) to amber Fe^3+(aq) in acidic medium.",
        learning_note="Demonstrates exact 1:5:8 stoichiometry and multi-ion charge conservation in an exothermic redox reaction.",
        config=ReactorConfig(
            reactions=[
                ReactionStep(
                    equation="MnO4-(aq) + 5 Fe^2+(aq) + 8 H+(aq) -> Mn^2+(aq) + 5 Fe^3+(aq) + 4 H2O(l)",
                    rate_law="mass_action",
                    pre_exp_a=4.0e3,
                    ea_kj=22.0,
                    forward_orders={"MnO4-(aq)": 1.0, "Fe^2+(aq)": 1.0, "H+(aq)": 1.0},
                )
            ],
            initial_concentrations={
                "MnO4-(aq)": 0.12,
                "Fe^2+(aq)": 0.50,
                "H+(aq)": 1.50,
                "Mn^2+(aq)": 0.0,
                "Fe^3+(aq)": 0.0,
                "H2O(l)": 55.5,
            },
            reactor_type="batch_isothermal",
            temperature_k=298.15,
            pressure_bar=1.0,
            volume_l=1.0,
            t_end_s=25.0,
            n_points=180,
        ),
    ),
    ReactionPreset(
        id="fischer_esterification",
        title="Fischer Esterification (Acid-Catalyzed)",
        category="Organic Synthesis",
        description="Reversible condensation of acetic acid and ethanol into ethyl acetate and water.",
        learning_note="Equilibrium-limited organic synthesis (K_eq ~ 4). Acid catalyst lowers Ea to accelerate equilibrium without shifting final K_eq.",
        config=ReactorConfig(
            reactions=[
                ReactionStep(
                    equation="CH3COOH(l) + C2H5OH(l) <=> CH3COOC2H5(l) + H2O(l)",
                    rate_law="mass_action",
                    pre_exp_a=8.0e4,
                    ea_kj=48.0,
                    catalyst_species="H+(aq)",
                    catalyst_ea_drop_kj=14.0,
                    reverse_a=2.0e4,
                    reverse_ea_kj=48.0,
                )
            ],
            initial_concentrations={
                "CH3COOH(l)": 2.0,
                "C2H5OH(l)": 2.0,
                "CH3COOC2H5(l)": 0.0,
                "H2O(l)": 0.0,
                "H+(aq)": 0.05,
            },
            reactor_type="batch_isothermal",
            temperature_k=351.15,
            pressure_bar=1.0,
            volume_l=1.0,
            t_end_s=80.0,
            n_points=180,
        ),
    ),
    ReactionPreset(
        id="methane_combustion",
        title="Adiabatic Methane Combustion (Thermal Runaway)",
        category="Combustion & Safety",
        description="Exothermic oxidation CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g) in an adiabatic vessel.",
        learning_note="Illustrates Arrhenius self-acceleration: reaction heat raises temperature T(t), exponentially accelerating rate k(T) and vessel pressure P(t)!",
        config=ReactorConfig(
            reactions=[
                ReactionStep(
                    equation="CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)",
                    rate_law="mass_action",
                    pre_exp_a=1.5e7,
                    ea_kj=95.0,
                    forward_orders={"CH4(g)": 1.0, "O2(g)": 1.0},
                )
            ],
            initial_concentrations={"CH4(g)": 0.50, "O2(g)": 1.00, "CO2(g)": 0.0, "H2O(g)": 0.0},
            reactor_type="batch_adiabatic",
            temperature_k=780.0,
            pressure_bar=1.5,
            volume_l=1.0,
            t_end_s=15.0,
            n_points=220,
            vessel_heat_capacity_j_k=450.0,
        ),
    ),
    ReactionPreset(
        id="series_selectivity",
        title="Consecutive Series Reaction (A -> B -> C)",
        category="Reaction Engineering",
        description="Optimize intermediate B before consecutive over-reaction converts it into unwanted byproduct C.",
        learning_note="Compare Batch/PFR vs CSTR! Peak [B] occurs at optimal residence time where formation rate equals degradation rate.",
        config=ReactorConfig(
            reactions=[
                ReactionStep(
                    equation="A -> B",
                    rate_law="mass_action",
                    pre_exp_a=2.0e3,
                    ea_kj=28.0,
                    delta_h_kj=-35.0,
                    delta_s_j=-10.0,
                    auto_balance=False,
                ),
                ReactionStep(
                    equation="B -> C",
                    rate_law="mass_action",
                    pre_exp_a=4.0e4,
                    ea_kj=40.0,
                    delta_h_kj=-25.0,
                    delta_s_j=-10.0,
                    auto_balance=False,
                ),
            ],
            initial_concentrations={"A": 2.0, "B": 0.0, "C": 0.0},
            reactor_type="batch_isothermal",
            temperature_k=330.0,
            pressure_bar=1.0,
            volume_l=1.0,
            t_end_s=40.0,
            n_points=200,
        ),
    ),
    ReactionPreset(
        id="competing_pathways",
        title="Competing Kinetic vs Thermodynamic Pathways",
        category="Organic & Selectivity",
        description="Parallel competing pathways A -> B (low Ea, kinetic) vs A -> C (high Ea, thermodynamic).",
        learning_note="Sweep temperature from 270 K to 420 K: low T favors kinetic product B, while high T unlocks the higher-barrier pathway to C.",
        config=ReactorConfig(
            reactions=[
                ReactionStep(
                    equation="A -> B",
                    rate_law="mass_action",
                    pre_exp_a=1.0e4,
                    ea_kj=30.0,
                    delta_h_kj=-20.0,
                    delta_s_j=-5.0,
                    auto_balance=False,
                ),
                ReactionStep(
                    equation="A -> C",
                    rate_law="mass_action",
                    pre_exp_a=2.5e7,
                    ea_kj=52.0,
                    delta_h_kj=-55.0,
                    delta_s_j=-5.0,
                    auto_balance=False,
                ),
            ],
            initial_concentrations={"A": 2.0, "B": 0.0, "C": 0.0},
            reactor_type="batch_isothermal",
            temperature_k=310.0,
            pressure_bar=1.0,
            volume_l=1.0,
            t_end_s=30.0,
            n_points=180,
        ),
    ),
    ReactionPreset(
        id="brusselator_oscillator",
        title="Brusselator Nonlinear Chemical Oscillator",
        category="Nonlinear & Oscillating",
        description="Autocatalytic reaction network (2 X + Y -> 3 X) exhibiting sustained Belousov-Zhabotinsky-type chemical oscillations.",
        learning_note="Far from thermodynamic equilibrium, cubic autocatalysis creates a Hopf bifurcation and periodic concentration waves!",
        config=ReactorConfig(
            reactions=[
                ReactionStep(
                    equation="A -> X",
                    rate_law="mass_action",
                    pre_exp_a=0.01,
                    ea_kj=0.0,
                    delta_h_kj=0.0,
                    delta_s_j=0.0,
                    auto_balance=False,
                ),
                ReactionStep(
                    equation="B + X -> Y + D",
                    rate_law="mass_action",
                    pre_exp_a=0.01,
                    ea_kj=0.0,
                    delta_h_kj=0.0,
                    delta_s_j=0.0,
                    auto_balance=False,
                ),
                ReactionStep(
                    equation="2 X + Y -> 3 X",
                    rate_law="mass_action",
                    pre_exp_a=1.0,
                    ea_kj=0.0,
                    delta_h_kj=0.0,
                    delta_s_j=0.0,
                    auto_balance=False,
                ),
                ReactionStep(
                    equation="X -> E",
                    rate_law="mass_action",
                    pre_exp_a=1.0,
                    ea_kj=0.0,
                    delta_h_kj=0.0,
                    delta_s_j=0.0,
                    auto_balance=False,
                ),
            ],
            initial_concentrations={"A": 100.0, "B": 300.0, "X": 1.5, "Y": 1.0, "D": 0.0, "E": 0.0},
            reactor_type="batch_isothermal",
            temperature_k=298.15,
            pressure_bar=1.0,
            volume_l=1.0,
            t_end_s=45.0,
            n_points=300,
        ),
    ),
    ReactionPreset(
        id="michaelis_menten",
        title="Enzymatic Michaelis-Menten Catalysis",
        category="Biochemistry",
        description="Enzyme-catalyzed substrate conversion S -> P with competitive inhibitor I and thermal denaturation.",
        learning_note="Shows zero-order saturation when [S] >> Km, first-order decay when [S] << Km, and enzyme thermal denaturation above 333 K.",
        config=ReactorConfig(
            reactions=[
                ReactionStep(
                    equation="Substrate -> Product",
                    rate_law="michaelis_menten",
                    enzyme_species="Enzyme",
                    substrate_species="Substrate",
                    inhibitor_species="Inhibitor",
                    k_cat=25.0,
                    km_mol_l=0.15,
                    ki_mol_l=0.05,
                    ea_kj=25.0,
                    delta_h_kj=-18.0,
                    delta_s_j=5.0,
                    auto_balance=False,
                )
            ],
            initial_concentrations={"Substrate": 1.0, "Product": 0.0, "Enzyme": 0.005, "Inhibitor": 0.02},
            reactor_type="batch_isothermal",
            temperature_k=310.15,
            pressure_bar=1.0,
            volume_l=1.0,
            t_end_s=30.0,
            n_points=180,
        ),
    ),
    ReactionPreset(
        id="photochemical_smog",
        title="Atmospheric Photochemical Ozone Cycle",
        category="Photochemistry",
        description="Sunlight-driven NO2 photolysis generating atomic O and tropospheric ozone O3(g).",
        learning_note="Photochemical step r = phi * I * [NO2] competes with O3 + NO titration to reach a photostationary Leighton steady state.",
        config=ReactorConfig(
            reactions=[
                ReactionStep(
                    equation="NO2(g) -> NO(g) + O(g)",
                    rate_law="photochemical",
                    pre_exp_a=0.12,
                    quantum_yield=0.85,
                    light_intensity=1.5,
                ),
                ReactionStep(
                    equation="O(g) + O2(g) -> O3(g)",
                    rate_law="mass_action",
                    pre_exp_a=5.0e3,
                    ea_kj=5.0,
                ),
                ReactionStep(
                    equation="NO(g) + O3(g) -> NO2(g) + O2(g)",
                    rate_law="mass_action",
                    pre_exp_a=2.0e3,
                    ea_kj=11.0,
                ),
            ],
            initial_concentrations={"NO2(g)": 0.25, "NO(g)": 0.02, "O2(g)": 8.5, "O(g)": 0.0, "O3(g)": 0.0},
            reactor_type="batch_isothermal",
            temperature_k=298.15,
            pressure_bar=1.0,
            volume_l=1.0,
            t_end_s=30.0,
            n_points=200,
        ),
    ),
    ReactionPreset(
        id="electrochemical_daniell",
        title="Electrochemical Daniell Cell (Zn / Cu2+)",
        category="Electrochemistry",
        description="Galvanic cell Zn(s) + Cu^2+(aq) -> Zn^2+(aq) + Cu(s) tracking live Nernst voltage E_cell(t).",
        learning_note="Watch cell voltage E(t) start near +1.10 V and decrease logarithmically according to the Nernst equation as Cu^2+ depletes.",
        config=ReactorConfig(
            reactions=[
                ReactionStep(
                    equation="Zn(s) + Cu^2+(aq) -> Zn^2+(aq) + Cu(s)",
                    rate_law="electrochemical",
                    e0_v=1.10,
                    n_electrons=2,
                    exchange_current_a=50.0,
                    applied_potential_v=1.18,
                    alpha_transfer=0.5,
                )
            ],
            initial_concentrations={"Zn(s)": 2.0, "Cu^2+(aq)": 1.0, "Zn^2+(aq)": 0.01, "Cu(s)": 0.5},
            reactor_type="batch_isothermal",
            temperature_k=298.15,
            pressure_bar=1.0,
            volume_l=1.0,
            t_end_s=60.0,
            n_points=180,
        ),
    ),
]

PRESETS_BY_ID: Dict[str, ReactionPreset] = {p.id: p for p in PRESETS}
