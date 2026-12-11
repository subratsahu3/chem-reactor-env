"""Tests for stiff kinetics ODE solver, all rate laws, all reactor modes, and all presets."""

from chemsim.kinetics import ReactionStep, ReactorConfig, run_parameter_sweep, simulate_reactor
from chemsim.presets import PRESETS, PRESETS_BY_ID


def test_all_presets_run_cleanly():
    assert len(PRESETS) >= 11
    for preset in PRESETS:
        res = simulate_reactor(preset.config)
        assert len(res.times_s) == len(res.temperatures_k) == len(res.pressures_bar)
        assert res.summary["mass_balance_drift_pct"] < 0.5
        for sp in res.species:
            assert all(c >= 0.0 for c in res.concentrations[sp])


def test_stiff_decay_analytical_accuracy():
    # First-order A -> B with k = 2.0 s^-1 at T=298.15 (Ea=0)
    cfg = ReactorConfig(
        reactions=[
            ReactionStep(
                equation="A -> B",
                pre_exp_a=2.0,
                ea_kj=0.0,
                delta_h_kj=0.0,
                delta_s_j=0.0,
                auto_balance=False,
            )
        ],
        initial_concentrations={"A": 1.0, "B": 0.0},
        t_end_s=2.0,
        n_points=50,
    )
    res = simulate_reactor(cfg)
    import math
    expected_a = math.exp(-4.0)
    assert abs(res.concentrations["A"][-1] - expected_a) < 1e-3
    assert abs((res.concentrations["A"][-1] + res.concentrations["B"][-1]) - 1.0) < 1e-6


def test_brusselator_sustained_oscillations():
    res = simulate_reactor(PRESETS_BY_ID["brusselator_oscillator"].config)
    x_vals = res.concentrations["X"]
    # Verify multiple peaks/valleys (non-monotonic oscillating trajectory)
    peaks = sum(
        1
        for i in range(1, len(x_vals) - 1)
        if x_vals[i] > x_vals[i - 1] and x_vals[i] > x_vals[i + 1]
    )
    assert peaks >= 3


def test_adiabatic_combustion_temperature_and_pressure_rise():
    res = simulate_reactor(PRESETS_BY_ID["methane_combustion"].config)
    assert res.safety["max_temperature_k"] > res.temperatures_k[0] + 150.0
    assert res.safety["runaway_risk"] in {"HIGH", "CRITICAL"}
    assert res.safety["max_pressure_bar"] > res.pressures_bar[0]


def test_cstr_steady_state_and_pfr_modes():
    step = ReactionStep(
        equation="A -> B",
        pre_exp_a=0.5,
        ea_kj=0.0,
        delta_h_kj=0.0,
        delta_s_j=0.0,
        auto_balance=False,
    )
    # CSTR steady state for 1st-order: C_A = C_A_in / (1 + k * tau) = 1.0 / (1 + 0.5*10) = 1/6
    cstr_cfg = ReactorConfig(
        reactions=[step],
        initial_concentrations={"A": 0.0, "B": 0.0},
        feed_concentrations={"A": 1.0, "B": 0.0},
        reactor_type="cstr",
        residence_time_s=10.0,
        t_end_s=150.0,
        n_points=80,
    )
    cstr_res = simulate_reactor(cstr_cfg)
    assert abs(cstr_res.concentrations["A"][-1] - (1.0 / 6.0)) < 5e-3

    pfr_cfg = ReactorConfig(
        reactions=[step],
        initial_concentrations={"A": 1.0, "B": 0.0},
        reactor_type="pfr",
        t_end_s=10.0,
        n_points=80,
    )
    pfr_res = simulate_reactor(pfr_cfg)
    # PFR conversion > CSTR conversion for positive-order reaction
    assert pfr_res.concentrations["A"][-1] < cstr_res.concentrations["A"][-1]


def test_eyring_and_langmuir_hinshelwood_rate_laws():
    ey_cfg = ReactorConfig(
        reactions=[
            ReactionStep(
                equation="A -> B",
                rate_law="eyring",
                delta_h_ddagger_kj=70.0,
                delta_s_ddagger_j=-10.0,
                auto_balance=False,
            )
        ],
        initial_concentrations={"A": 1.0, "B": 0.0},
        temperature_k=320.0,
        t_end_s=20.0,
    )
    ey_res = simulate_reactor(ey_cfg)
    assert ey_res.concentrations["B"][-1] > 0.05

    lh_cfg = ReactorConfig(
        reactions=[
            ReactionStep(
                equation="CO(g) + O2(g) -> CO2(g)",
                rate_law="langmuir_hinshelwood",
                pre_exp_a=20.0,
                ea_kj=10.0,
                adsorption_k={"CO(g)": 5.0, "O2(g)": 2.0},
                auto_balance=False,
            )
        ],
        initial_concentrations={"CO(g)": 1.0, "O2(g)": 1.0, "CO2(g)": 0.0},
        t_end_s=15.0,
    )
    lh_res = simulate_reactor(lh_cfg)
    assert lh_res.concentrations["CO2(g)"][-1] > 0.1


def test_parameter_sweep_haber_bosch_pressure():
    base = PRESETS_BY_ID["haber_bosch"].config
    sweep = run_parameter_sweep(
        base,
        parameter="pressure_bar",
        values=[20.0, 100.0, 300.0],
        target_species="NH3(g)",
    )
    pts = sweep["points"]
    assert pts[2]["target_final"] > pts[0]["target_final"]
