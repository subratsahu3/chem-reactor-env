"""Curated standard thermochemical database (298.15 K, 1 bar) + group/atom fallback estimator."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional

from chemsim.elements import ELEMENTS


@dataclass(frozen=True)
class SpeciesThermo:
    formula: str
    name: str
    phase: str  # g, l, s, aq
    dh_f: float  # Standard enthalpy of formation at 298.15 K (kJ/mol)
    dg_f: float  # Standard Gibbs free energy of formation at 298.15 K (kJ/mol)
    s_0: float   # Standard molar entropy at 298.15 K (J/(mol*K))
    cp: float    # Standard molar heat capacity at 298.15 K (J/(mol*K))
    source: str = "NIST/JANAF"
    color_hex: Optional[str] = None
    hazard: Optional[str] = None


# Standard thermodynamic reference data (298.15 K, 1 bar)
# Units: dh_f (kJ/mol), dg_f (kJ/mol), s_0 (J/mol/K), cp (J/mol/K)
THERMO_DB: Dict[str, SpeciesThermo] = {}


def _reg(
    formula: str,
    name: str,
    phase: str,
    dh_f: float,
    dg_f: float,
    s_0: float,
    cp: float,
    color_hex: Optional[str] = None,
    hazard: Optional[str] = None,
) -> None:
    key = f"{formula}({phase})"
    THERMO_DB[key] = SpeciesThermo(
        formula=formula,
        name=name,
        phase=phase,
        dh_f=dh_f,
        dg_f=dg_f,
        s_0=s_0,
        cp=cp,
        color_hex=color_hex,
        hazard=hazard,
    )


# --- Elements & Simple Gases ---
_reg("H2", "Hydrogen", "g", 0.0, 0.0, 130.68, 28.84, hazard="Flammable gas")
_reg("O2", "Oxygen", "g", 0.0, 0.0, 205.15, 29.38, hazard="Oxidizer")
_reg("N2", "Nitrogen", "g", 0.0, 0.0, 191.61, 29.12)
_reg("Cl2", "Chlorine", "g", 0.0, 0.0, 223.08, 33.95, color_hex="#b5e61d", hazard="Toxic oxidizer")
_reg("Br2", "Bromine", "l", 0.0, 0.0, 152.21, 75.69, color_hex="#8b2500", hazard="Corrosive toxic")
_reg("Br2", "Bromine vapor", "g", 30.91, 3.14, 245.47, 36.02, color_hex="#a53810", hazard="Toxic vapor")
_reg("I2", "Iodine", "s", 0.0, 0.0, 116.14, 54.44, color_hex="#4b0082")
_reg("I2", "Iodine vapor", "g", 62.42, 19.33, 260.69, 36.90, color_hex="#8a2be2")
_reg("F2", "Fluorine", "g", 0.0, 0.0, 202.79, 31.30, color_hex="#e6f598", hazard="Extreme oxidizer")
_reg("C", "Carbon (graphite)", "s", 0.0, 0.0, 5.74, 8.53, color_hex="#222222")
_reg("S", "Sulfur (rhombic)", "s", 0.0, 0.0, 32.05, 22.64, color_hex="#e6d800")
_reg("P", "Phosphorus (white)", "s", 0.0, 0.0, 41.09, 23.84, hazard="Pyrophoric")
_reg("Fe", "Iron", "s", 0.0, 0.0, 27.28, 25.10, color_hex="#6c757d")
_reg("Cu", "Copper", "s", 0.0, 0.0, 33.15, 24.44, color_hex="#b87333")
_reg("Zn", "Zinc", "s", 0.0, 0.0, 41.63, 25.40, color_hex="#9aa5b1")
_reg("Al", "Aluminum", "s", 0.0, 0.0, 28.30, 24.20, color_hex="#c0c5ce")
_reg("Mg", "Magnesium", "s", 0.0, 0.0, 32.67, 24.87, color_hex="#d8dee9", hazard="Flammable solid")
_reg("Na", "Sodium", "s", 0.0, 0.0, 51.30, 28.23, color_hex="#ced4da", hazard="Water-reactive")
_reg("K", "Potassium", "s", 0.0, 0.0, 64.68, 29.60, color_hex="#ced4da", hazard="Water-reactive")
_reg("Ca", "Calcium", "s", 0.0, 0.0, 41.59, 25.93, color_hex="#adb5bd")
_reg("Ag", "Silver", "s", 0.0, 0.0, 42.55, 25.35, color_hex="#e5e7eb")
_reg("Pt", "Platinum", "s", 0.0, 0.0, 41.63, 25.86, color_hex="#d1d5db")

# --- Small Inorganics, Water, Acids, Bases, Oxides ---
_reg("H2O", "Water", "l", -285.83, -237.14, 69.95, 75.38, color_hex="#38bdf8")
_reg("H2O", "Steam", "g", -241.83, -228.58, 188.84, 33.59, color_hex="#bae6fd")
_reg("H2O2", "Hydrogen peroxide", "l", -187.78, -120.42, 109.6, 89.1, color_hex="#7dd3fc", hazard="Strong oxidizer")
_reg("H2O2", "Hydrogen peroxide (aq)", "aq", -191.17, -134.03, 143.9, 89.0, color_hex="#7dd3fc", hazard="Oxidizer")
_reg("CO", "Carbon monoxide", "g", -110.53, -137.16, 197.66, 29.14, hazard="Toxic flammable gas")
_reg("CO2", "Carbon dioxide", "g", -393.51, -394.38, 213.78, 37.13)
_reg("NH3", "Ammonia", "g", -45.90, -16.41, 192.77, 35.06, hazard="Toxic corrosive gas")
_reg("NH3", "Ammonia (aq)", "aq", -80.29, -26.50, 111.3, 75.0)
_reg("NO", "Nitric oxide", "g", 91.27, 87.60, 210.76, 29.85, hazard="Toxic oxidizer")
_reg("NO2", "Nitrogen dioxide", "g", 33.10, 51.26, 240.04, 37.20, color_hex="#b45309", hazard="Toxic oxidizer")
_reg("N2O4", "Dinitrogen tetroxide", "g", 11.11, 99.80, 304.38, 79.16, color_hex="#fef08a", hazard="Toxic oxidizer")
_reg("N2O", "Nitrous oxide", "g", 81.60, 103.70, 219.99, 38.62)
_reg("O3", "Ozone", "g", 142.67, 163.20, 238.92, 39.24, color_hex="#93c5fd", hazard="Strong oxidizer")
_reg("O", "Oxygen atom", "g", 249.18, 231.73, 161.06, 21.91)
_reg("SO2", "Sulfur dioxide", "g", -296.81, -300.13, 248.22, 39.87, hazard="Toxic gas")
_reg("SO3", "Sulfur trioxide", "g", -395.77, -371.06, 256.77, 50.67, hazard="Corrosive")
_reg("H2S", "Hydrogen sulfide", "g", -20.63, -33.44, 205.81, 34.23, hazard="Toxic flammable gas")
_reg("HCl", "Hydrogen chloride", "g", -92.31, -95.30, 186.90, 29.14, hazard="Corrosive gas")
_reg("HCl", "Hydrochloric acid", "aq", -167.16, -131.23, 56.5, -136.4, hazard="Strong acid")
_reg("HNO3", "Nitric acid", "l", -174.10, -80.71, 155.60, 109.87, hazard="Strong acid / oxidizer")
_reg("HNO3", "Nitric acid (aq)", "aq", -207.36, -111.25, 146.4, -86.6, hazard="Strong acid")
_reg("H2SO4", "Sulfuric acid", "l", -813.99, -690.00, 156.90, 138.91, hazard="Strong corrosive acid")
_reg("H2SO4", "Sulfuric acid (aq)", "aq", -909.27, -744.53, 20.1, -293.0, hazard="Strong acid")
_reg("NaOH", "Sodium hydroxide", "s", -425.61, -379.49, 64.46, 59.54, hazard="Strong base")
_reg("NaOH", "Sodium hydroxide (aq)", "aq", -470.11, -419.15, 48.1, -102.0, hazard="Strong base")
_reg("NaCl", "Sodium chloride", "s", -411.15, -384.14, 72.13, 50.50, color_hex="#f8fafc")
_reg("NaCl", "Sodium chloride (aq)", "aq", -407.27, -393.13, 115.5, -90.0)
_reg("CaCO3", "Calcium carbonate", "s", -1206.92, -1128.79, 92.9, 81.88, color_hex="#f1f5f9")
_reg("CaO", "Calcium oxide", "s", -635.09, -604.03, 39.75, 42.80, color_hex="#e2e8f0")
_reg("Ca(OH)2", "Calcium hydroxide", "s", -986.09, -898.49, 83.39, 87.49)
_reg("Fe2O3", "Iron(III) oxide", "s", -824.2, -742.2, 87.40, 103.85, color_hex="#991b1b")
_reg("Fe3O4", "Magnetite", "s", -1118.4, -1015.4, 146.4, 143.4, color_hex="#1f2937")
_reg("Al2O3", "Aluminum oxide", "s", -1675.7, -1582.3, 50.92, 79.04, color_hex="#f8fafc")
_reg("CuO", "Copper(II) oxide", "s", -157.3, -129.7, 42.63, 42.30, color_hex="#111827")
_reg("CuSO4", "Copper(II) sulfate", "s", -771.36, -662.2, 109.2, 98.9, color_hex="#e2e8f0")
_reg("CuSO4·5H2O", "Copper(II) sulfate pentahydrate", "s", -2279.7, -1880.0, 300.4, 280.0, color_hex="#0284c7")
_reg("AgCl", "Silver chloride", "s", -127.01, -109.79, 96.25, 50.79, color_hex="#f8fafc")
_reg("KMnO4", "Potassium permanganate", "s", -837.2, -737.6, 171.71, 117.6, color_hex="#7e22ce", hazard="Strong oxidizer")
_reg("KClO3", "Potassium chlorate", "s", -397.73, -296.25, 143.1, 100.25, hazard="Strong oxidizer")
_reg("KCl", "Potassium chloride", "s", -436.75, -409.14, 82.59, 51.30)

# --- Aqueous Ions & Electrons ---
_reg("H+", "Hydrogen ion (proton)", "aq", 0.0, 0.0, 0.0, 0.0)
_reg("OH-", "Hydroxide ion", "aq", -229.99, -157.24, -10.75, -148.5)
_reg("e-", "Electron", "aq", 0.0, 0.0, 0.0, 0.0)
_reg("Na+", "Sodium ion", "aq", -240.12, -261.91, 59.0, 46.4)
_reg("K+", "Potassium ion", "aq", -252.38, -283.27, 102.5, 21.8)
_reg("Cl-", "Chloride ion", "aq", -167.16, -131.23, 56.5, -136.4)
_reg("NO3-", "Nitrate ion", "aq", -205.0, -108.74, 146.4, -86.6)
_reg("SO4^2-", "Sulfate ion", "aq", -909.27, -744.53, 20.1, -293.0)
_reg("CO3^2-", "Carbonate ion", "aq", -677.14, -527.81, -56.9, -200.0)
_reg("HCO3-", "Bicarbonate ion", "aq", -691.99, -586.77, 91.2, -30.0)
_reg("NH4+", "Ammonium ion", "aq", -132.51, -79.31, 113.4, 79.9)
_reg("Fe^2+", "Iron(II) ion", "aq", -89.1, -78.90, -137.7, -33.0, color_hex="#a7f3d0")
_reg("Fe^3+", "Iron(III) ion", "aq", -48.5, -4.7, -315.9, -140.0, color_hex="#fbbf24")
_reg("Cu^2+", "Copper(II) ion", "aq", 64.77, 65.49, -99.6, -30.0, color_hex="#0ea5e9")
_reg("Zn^2+", "Zinc(II) ion", "aq", -153.89, -147.06, -112.1, -30.0)
_reg("Ag+", "Silver(I) ion", "aq", 105.58, 77.11, 72.68, 21.8)
_reg("MnO4-", "Permanganate ion", "aq", -541.4, -447.2, 191.2, -82.0, color_hex="#9333ea", hazard="Strong oxidizer")
_reg("Mn^2+", "Manganese(II) ion", "aq", -220.75, -228.1, -73.6, 50.0, color_hex="#fbcfe8")
_reg("Cr2O7^2-", "Dichromate ion", "aq", -1490.3, -1301.1, 261.9, -50.0, color_hex="#ea580c", hazard="Strong oxidizer")
_reg("Cr^3+", "Chromium(III) ion", "aq", -256.0, -215.5, -307.0, -100.0, color_hex="#15803d")

# --- Organic & Biochemical Species ---
_reg("CH4", "Methane", "g", -74.87, -50.77, 186.25, 35.69, hazard="Flammable gas")
_reg("C2H6", "Ethane", "g", -84.0, -32.82, 229.16, 52.49, hazard="Flammable gas")
_reg("C2H4", "Ethylene", "g", 52.47, 68.42, 219.32, 42.90, hazard="Flammable gas")
_reg("C2H2", "Acetylene", "g", 227.40, 209.20, 200.93, 44.04, hazard="Explosive flammable gas")
_reg("C3H8", "Propane", "g", -104.68, -23.49, 270.31, 73.60, hazard="Flammable gas")
_reg("C4H10", "n-Butane", "g", -125.79, -17.15, 310.23, 97.45, hazard="Flammable gas")
_reg("C6H6", "Benzene", "l", 49.08, 124.50, 173.40, 136.00, hazard="Carcinogenic flammable")
_reg("C6H6", "Benzene (g)", "g", 82.93, 129.66, 269.20, 82.40, hazard="Carcinogenic flammable")
_reg("C8H18", "Octane", "l", -250.3, 6.4, 358.0, 254.0, hazard="Flammable liquid")
_reg("CH3OH", "Methanol", "l", -238.66, -166.27, 126.80, 81.10, hazard="Flammable toxic")
_reg("CH3OH", "Methanol (g)", "g", -201.00, -162.30, 239.90, 44.10, hazard="Flammable toxic")
_reg("C2H5OH", "Ethanol", "l", -277.69, -174.78, 160.70, 112.30, hazard="Flammable liquid")
_reg("C2H5OH", "Ethanol (aq)", "aq", -288.3, -181.64, 148.5, 112.0)
_reg("CH2O", "Formaldehyde", "g", -108.57, -102.53, 218.77, 35.40, hazard="Toxic")
_reg("CH3CHO", "Acetaldehyde", "l", -192.30, -128.12, 160.2, 89.0, hazard="Flammable")
_reg("HCOOH", "Formic acid", "l", -424.72, -361.35, 128.95, 99.04, hazard="Corrosive acid")
_reg("CH3COOH", "Acetic acid", "l", -484.50, -389.90, 159.80, 123.30, hazard="Weak corrosive acid")
_reg("CH3COOH", "Acetic acid (aq)", "aq", -485.76, -396.46, 178.70, 123.0)
_reg("CH3COO-", "Acetate ion", "aq", -486.01, -369.31, 86.60, -6.30)
_reg("CH3COOC2H5", "Ethyl acetate", "l", -479.0, -332.7, 259.4, 170.1, hazard="Flammable ester")
_reg("C6H12O6", "D-Glucose", "s", -1273.3, -910.4, 212.1, 218.6)
_reg("C6H12O6", "D-Glucose (aq)", "aq", -1263.1, -917.2, 264.0, 325.0)
_reg("CO(NH2)2", "Urea", "s", -333.51, -197.33, 104.60, 93.14)
_reg("C3H6O", "Acetone", "l", -248.1, -155.4, 200.4, 125.5, hazard="Flammable")

# Alias formulas (without charge caret or alternate ordering)
ALIAS_MAP: Dict[str, str] = {
    "SO4-2": "SO4^2-",
    "SO4--": "SO4^2-",
    "CO3-2": "CO3^2-",
    "CO3--": "CO3^2-",
    "Fe+2": "Fe^2+",
    "Fe2+": "Fe^2+",
    "Fe+3": "Fe^3+",
    "Fe3+": "Fe^3+",
    "Cu+2": "Cu^2+",
    "Cu2+": "Cu^2+",
    "Zn+2": "Zn^2+",
    "Zn2+": "Zn^2+",
    "Mn+2": "Mn^2+",
    "Mn2+": "Mn^2+",
    "Cr+3": "Cr^3+",
    "Cr3+": "Cr^3+",
    "Cr2O7-2": "Cr2O7^2-",
    "CuSO4.5H2O": "CuSO4·5H2O",
    "C2H4O2": "CH3COOH",
    "C2H6O": "C2H5OH",
    "C4H8O2": "CH3COOC2H5",
}


def lookup_species_thermo(
    formula: str,
    phase: Optional[str] = None,
    atom_counts: Optional[Dict[str, int]] = None,
    charge: int = 0,
) -> SpeciesThermo:
    """
    Look up standard thermochemical properties at 298.15 K.
    Falls back cleanly to a chemically-informed empirical group/atom estimator
    if the species is novel or custom.
    """
    canonical = ALIAS_MAP.get(formula, formula)

    # Exact phase match first
    if phase:
        key = f"{canonical}({phase})"
        if key in THERMO_DB:
            return THERMO_DB[key]

    # Preferred default phase order
    default_order = ("aq", "l", "g", "s") if charge != 0 else ("g", "l", "s", "aq")
    for p in default_order:
        key = f"{canonical}({p})"
        if key in THERMO_DB:
            return THERMO_DB[key]

    # Estimate thermochemical properties for unknown/custom species
    # Pure monatomic/diatomic homonuclear element check -> standard reference state ~0
    counts = atom_counts or {}
    inferred_phase = phase or ("aq" if charge != 0 else ("g" if len(counts) <= 2 and set(counts) <= {"H", "N", "O", "F", "Cl", "C"} else "s"))

    if len(counts) == 1 and charge == 0:
        sym, n = next(iter(counts.items()))
        el = ELEMENTS.get(sym)
        if el:
            is_std = (
                (el.standard_state == "solid" and n == 1)
                or (sym in {"H", "N", "O", "F", "Cl"} and n == 2)
                or (el.category == "noble_gas" and n == 1)
            )
            if is_std:
                return SpeciesThermo(
                    formula=formula,
                    name=f"{el.name} (standard state)",
                    phase=el.standard_state[0],
                    dh_f=0.0,
                    dg_f=0.0,
                    s_0=150.0 if el.standard_state == "gas" else 35.0,
                    cp=29.0 if el.standard_state == "gas" else 25.0,
                    source="Elemental reference",
                )

    # Empirical bond-additivity / atom-contribution estimator (kJ/mol)
    # Gives physically reasonable thermochemistry for custom organics/inorganics
    total_atoms = sum(counts.values())
    n_c = counts.get("C", 0)
    n_h = counts.get("H", 0)
    n_o = counts.get("O", 0)
    n_n = counts.get("N", 0)
    n_hal = sum(counts.get(x, 0) for x in ("F", "Cl", "Br", "I"))
    n_other = total_atoms - n_c - n_h - n_o - n_n - n_hal

    dh_est = -35.0 * n_c - 15.0 * n_h - 145.0 * n_o + 20.0 * n_n - 85.0 * n_hal - 180.0 * n_other
    if charge != 0:
        dh_est -= 120.0 * abs(charge)

    s_est = (165.0 if inferred_phase == "g" else 90.0) + 18.0 * max(0, total_atoms - 1)
    if inferred_phase == "aq" and charge != 0:
        s_est -= 35.0 * abs(charge)
    s_est = max(10.0, s_est)

    # Approximate T*DeltaS_f ~ -0.045 * total_atoms * 298.15
    dg_est = dh_est + 0.042 * max(1, total_atoms) * 298.15 * 0.5
    cp_est = (28.0 if inferred_phase == "g" else 45.0) + 14.0 * max(0, total_atoms - 1)

    return SpeciesThermo(
        formula=formula,
        name=f"{formula} (estimated)",
        phase=inferred_phase,
        dh_f=round(dh_est, 2),
        dg_f=round(dg_est, 2),
        s_0=round(s_est, 2),
        cp=round(cp_est, 2),
        source="Empirical group/atom estimator",
    )
