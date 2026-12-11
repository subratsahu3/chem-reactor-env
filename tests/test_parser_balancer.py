"""Tests for chemical formula parsing and exact stoichiometric/charge balancing."""

import pytest

from chemsim.balancer import BalanceError, balance_equation
from chemsim.parser import FormulaParseError, parse_equation, parse_species


def test_parse_nested_complex_and_hydrate():
    sp = parse_species("K4[Fe(CN)6]")
    assert sp.atoms == {"K": 4, "Fe": 1, "C": 6, "N": 6}
    assert sp.charge == 0

    hyd = parse_species("CuSO4·5H2O(s)")
    assert hyd.atoms == {"Cu": 1, "S": 1, "O": 9, "H": 10}
    assert hyd.phase == "s"


def test_parse_ions_and_electrons():
    assert parse_species("MnO4-(aq)").charge == -1
    assert parse_species("Fe^3+(aq)").charge == 3
    assert parse_species("Fe3+(aq)").charge == 3
    assert parse_species("SO4^2-").charge == -2
    assert parse_species("NH4+").atoms == {"N": 1, "H": 4}
    assert parse_species("NH4+").charge == 1
    assert parse_species("N3-").atoms == {"N": 3}
    assert parse_species("N3-").charge == -1
    e = parse_species("e-")
    assert e.atoms == {}
    assert e.charge == -1


def test_balance_combustion_and_complex_inorganic():
    b1 = balance_equation("C8H18 + O2 -> CO2 + H2O")
    assert [c for c, _ in b1.reactants] == [2, 25]
    assert [c for c, _ in b1.products] == [16, 18]

    # Classic tough ferrocyanide oxidation-like inorganic balance
    b2 = balance_equation("K4[Fe(CN)6] + H2SO4 + H2O -> K2SO4 + FeSO4 + (NH4)2SO4 + CO")
    assert [c for c, _ in b2.reactants] == [1, 6, 6]
    assert [c for c, _ in b2.products] == [2, 1, 3, 6]


def test_balance_ionic_redox_equations():
    b_mno4 = balance_equation("MnO4-(aq) + Fe^2+(aq) + H+(aq) -> Mn^2+(aq) + Fe^3+(aq) + H2O(l)")
    assert [c for c, _ in b_mno4.reactants] == [1, 5, 8]
    assert [c for c, _ in b_mno4.products] == [1, 5, 4]
    assert b_mno4.charge_balance == 17  # (-1) + 5*(+2) + 8*(+1) = +17 on both sides

    b_cr = balance_equation("Cr2O7^2-(aq) + Fe^2+(aq) + H+(aq) -> Cr^3+(aq) + Fe^3+(aq) + H2O(l)")
    assert [c for c, _ in b_cr.reactants] == [1, 6, 14]
    assert [c for c, _ in b_cr.products] == [2, 6, 7]


def test_invalid_formula_and_impossible_balance():
    with pytest.raises(FormulaParseError):
        parse_species("Xx2O3")

    with pytest.raises(BalanceError):
        balance_equation("H2 + O2 -> CO2")

    with pytest.raises(BalanceError):
        # Missing product element or underdetermined
        balance_equation("H2O -> H2")
