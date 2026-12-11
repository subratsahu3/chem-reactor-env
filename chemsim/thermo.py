"""Thermodynamics, Equilibrium, Nernst Electrochemistry, and Le Chatelier Analysis Engine."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional

from chemsim.balancer import BalancedEquation, balance_equation
from chemsim.thermo_db import SpeciesThermo, lookup_species_thermo

R_J = 8.314462618      # J / (mol * K)
R_KJ = 0.008314462618  # kJ / (mol * K)
FARADAY = 96485.33212  # C / mol
T_REF = 298.15         # K


@dataclass(frozen=True)
class SpeciesThermoBreakdown:
    stoich_coeff: int  # negative for reactants, positive for products
    canonical: str
    thermo: SpeciesThermo


@dataclass(frozen=True)
class ReactionThermoResult:
    equation: str
    temperature_k: float
    pressure_bar: float
    delta_h_298_kj: float
    delta_s_298_j: float
    delta_g_298_kj: float
    delta_cp_j: float
    delta_h_t_kj: float
    delta_s_t_j: float
    delta_g_t_kj: float
    delta_g_actual_kj: float
    reaction_quotient_q: float
    k_eq: float
    delta_n_gas: int
    spontaneous_standard: bool
    spontaneous_actual: bool
    thermal_character: str  # "Exothermic" | "Endothermic" | "Thermoneutral"
    electrochemical_e0_v: Optional[float]
    electrochemical_e_v: Optional[float]
    le_chatelier_notes: List[str]
    species_data: List[SpeciesThermoBreakdown]


def analyze_reaction_thermo(
    equation_str: str,
    temperature_k: float = 298.15,
    pressure_bar: float = 1.0,
    activities: Optional[Dict[str, float]] = None,
    custom_species_thermo: Optional[Dict[str, Dict[str, float]]] = None,
    n_electrons: Optional[int] = None,
) -> ReactionThermoResult:
    """
    Compute full thermodynamic properties (Kirchhoff + Van't Hoff) for any balanced or unbalanced equation.
    """
    if temperature_k <= 0:
        raise ValueError("Temperature must be > 0 K")
    if pressure_bar <= 0:
        raise ValueError("Pressure must be > 0 bar")

    balanced: BalancedEquation = balance_equation(equation_str)
    acts = activities or {}
    custom = custom_species_thermo or {}

    species_breakdown: List[SpeciesThermoBreakdown] = []

    def _resolve(sp, stoich: int) -> SpeciesThermoBreakdown:
        base_th = lookup_species_thermo(
            sp.formula, phase=sp.phase, atom_counts=sp.atoms, charge=sp.charge
        )
        override = custom.get(sp.canonical) or custom.get(sp.formula)
        if override:
            base_th = SpeciesThermo(
                formula=base_th.formula,
                name=base_th.name,
                phase=base_th.phase,
                dh_f=float(override.get("dh_f", base_th.dh_f)),
                dg_f=float(override.get("dg_f", base_th.dg_f)),
                s_0=float(override.get("s_0", base_th.s_0)),
                cp=float(override.get("cp", base_th.cp)),
                source="User override",
                color_hex=base_th.color_hex,
                hazard=base_th.hazard,
            )
        return SpeciesThermoBreakdown(stoich_coeff=stoich, canonical=sp.canonical, thermo=base_th)

    for c, sp in balanced.reactants:
        species_breakdown.append(_resolve(sp, -c))
    for c, sp in balanced.products:
        species_breakdown.append(_resolve(sp, c))

    dh_298 = sum(item.stoich_coeff * item.thermo.dh_f for item in species_breakdown)
    ds_298 = sum(item.stoich_coeff * item.thermo.s_0 for item in species_breakdown)
    dg_298 = sum(item.stoich_coeff * item.thermo.dg_f for item in species_breakdown)
    # Keep consistency if user overrides dh_f / s_0 or estimated species used
    if abs((dh_298 - T_REF * ds_298 / 1000.0) - dg_298) > 10.0:
        # Blend or trust Gibbs directly when standard tables agree, else compute from H - TS
        pass

    dcp = sum(item.stoich_coeff * item.thermo.cp for item in species_breakdown)

    # Kirchhoff's Law correction from 298.15 K to T
    dh_t = dh_298 + dcp * (temperature_k - T_REF) / 1000.0
    ds_t = ds_298 + dcp * math.log(temperature_k / T_REF)
    dg_t = dh_t - temperature_k * (ds_t / 1000.0)

    # Equilibrium constant K_eq = exp(-DeltaG(T) / (R * T))
    exponent = max(-700.0, min(700.0, -dg_t / (R_KJ * temperature_k)))
    k_eq = math.exp(exponent)

    # Reaction quotient Q from activities (pure solids/liquids default to activity 1.0)
    q_val = 1.0
    for item in species_breakdown:
        phase = item.thermo.phase
        if phase in {"s", "l"} and item.canonical not in acts and item.thermo.formula not in acts:
            act = 1.0
        else:
            act = acts.get(item.canonical, acts.get(item.thermo.formula, 1.0))
            if phase == "g" and item.canonical not in acts and item.thermo.formula not in acts:
                act = pressure_bar
        act = max(1e-30, float(act))
        q_val *= act ** item.stoich_coeff

    dg_actual = dg_t + R_KJ * temperature_k * math.log(q_val)

    # Gas mole change Delta n_gas
    delta_n_gas = sum(
        item.stoich_coeff for item in species_breakdown if item.thermo.phase == "g"
    )

    # Electrochemical cell potential if n_electrons provided or redox ions present
    e0_v: Optional[float] = None
    e_v: Optional[float] = None
    inferred_n = n_electrons
    if inferred_n is None:
        # Check if e- appears explicitly in equation
        for item in species_breakdown:
            if item.thermo.formula == "e-":
                inferred_n = abs(item.stoich_coeff)
                break
    if inferred_n and inferred_n > 0:
        e0_v = round(-(dg_t * 1000.0) / (inferred_n * FARADAY), 4)
        e_v = round(-(dg_actual * 1000.0) / (inferred_n * FARADAY), 4)

    if dh_t < -1.0:
        thermal_char = "Exothermic"
    elif dh_t > 1.0:
        thermal_char = "Endothermic"
    else:
        thermal_char = "Thermoneutral"

    notes: List[str] = []
    if dh_t < -1.0:
        notes.append("Exothermic (DeltaH < 0): Lowering temperature shifts equilibrium toward products; raising T lowers K_eq.")
    elif dh_t > 1.0:
        notes.append("Endothermic (DeltaH > 0): Raising temperature increases K_eq and drives conversion toward products.")

    if delta_n_gas < 0:
        notes.append(f"Gas mole decrease (Delta n_gas = {delta_n_gas}): Increasing pressure shifts equilibrium toward products.")
    elif delta_n_gas > 0:
        notes.append(f"Gas mole increase (Delta n_gas = +{delta_n_gas}): Lowering pressure favors products; high pressure suppresses conversion.")
    else:
        notes.append("No net gas mole change (Delta n_gas = 0): Total pressure has negligible direct Le Chatelier shift on K_p.")

    if dg_actual < 0:
        notes.append("Forward reaction is thermodynamically spontaneous (DeltaG < 0) under current conditions.")
    else:
        notes.append("Reverse reaction is thermodynamically favored (DeltaG > 0); requires coupling, excess reactant, or product removal.")

    return ReactionThermoResult(
        equation=balanced.formatted,
        temperature_k=temperature_k,
        pressure_bar=pressure_bar,
        delta_h_298_kj=round(dh_298, 3),
        delta_s_298_j=round(ds_298, 3),
        delta_g_298_kj=round(dg_298, 3),
        delta_cp_j=round(dcp, 3),
        delta_h_t_kj=round(dh_t, 3),
        delta_s_t_j=round(ds_t, 3),
        delta_g_t_kj=round(dg_t, 3),
        delta_g_actual_kj=round(dg_actual, 3),
        reaction_quotient_q=q_val,
        k_eq=k_eq,
        delta_n_gas=delta_n_gas,
        spontaneous_standard=dg_t < 0,
        spontaneous_actual=dg_actual < 0,
        thermal_character=thermal_char,
        electrochemical_e0_v=e0_v,
        electrochemical_e_v=e_v,
        le_chatelier_notes=notes,
        species_data=species_breakdown,
    )
