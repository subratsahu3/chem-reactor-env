"""Tests for thermodynamics, Kirchhoff/Van't Hoff scaling, and electrochemistry."""

from chemsim.thermo import analyze_reaction_thermo


def test_haber_bosch_thermo_298k_and_723k():
    res_298 = analyze_reaction_thermo("N2(g) + 3 H2(g) <=> 2 NH3(g)", temperature_k=298.15)
    assert res_298.thermal_character == "Exothermic"
    assert abs(res_298.delta_h_298_kj - (-91.8)) < 0.2
    assert res_298.k_eq > 1e5
    assert res_298.delta_n_gas == -2

    # At 723 K, exothermic Haber-Bosch K_eq drops sharply
    res_723 = analyze_reaction_thermo("N2(g) + 3 H2(g) <=> 2 NH3(g)", temperature_k=723.15, pressure_bar=200.0)
    assert res_723.k_eq < res_298.k_eq
    assert res_723.delta_h_t_kj < 0


def test_daniell_cell_standard_potential():
    res = analyze_reaction_thermo(
        "Zn(s) + Cu^2+(aq) -> Zn^2+(aq) + Cu(s)",
        temperature_k=298.15,
        n_electrons=2,
    )
    assert res.electrochemical_e0_v is not None
    # Zn/Cu2+ standard potential is ~ +1.10 V
    assert 1.05 < res.electrochemical_e0_v < 1.15
    assert res.spontaneous_standard is True


def test_unknown_custom_species_fallback():
    res = analyze_reaction_thermo("C5H12 + 8 O2 -> 5 CO2 + 6 H2O")
    assert res.delta_h_t_kj < 0
    assert res.thermal_character == "Exothermic"
