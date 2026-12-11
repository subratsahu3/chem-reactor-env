"""FastAPI REST server and static web workbench host for ChemSimLab."""

from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, List, Literal, Optional

from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from chemsim.balancer import BalanceError, balance_equation
from chemsim.kinetics import (
    RateLawType,
    ReactionStep,
    ReactorConfig,
    ReactorType,
    run_parameter_sweep,
    simulate_reactor,
)
from chemsim.parser import FormulaParseError, parse_species
from chemsim.presets import PRESETS, PRESETS_BY_ID
from chemsim.thermo import analyze_reaction_thermo
from chemsim.thermo_db import THERMO_DB

STATIC_DIR = Path(__file__).parent / "static"

app = FastAPI(
    title="ChemSimLab — Universal Virtual Chemical Reaction Environment",
    version="0.1.0",
    description="Stoichiometry, thermodynamics, stiff multi-physics kinetics, reactor simulation, and safety analysis.",
)

if STATIC_DIR.exists():
    app.mount("/static", StaticFiles(directory=str(STATIC_DIR)), name="static")


# --- Pydantic Schemas ---


class ParseRequest(BaseModel):
    formula: str


class BalanceRequest(BaseModel):
    equation: str


class ThermoRequest(BaseModel):
    equation: str
    temperature_k: float = Field(default=298.15, gt=0)
    pressure_bar: float = Field(default=1.0, gt=0)
    activities: Dict[str, float] = Field(default_factory=dict)
    n_electrons: Optional[int] = None


class ReactionStepModel(BaseModel):
    equation: str
    rate_law: RateLawType = "mass_action"
    pre_exp_a: float = 1.0e5
    ea_kj: float = 45.0
    temp_exponent_n: float = 0.0
    delta_h_ddagger_kj: float = 45.0
    delta_s_ddagger_j: float = -40.0
    reversible: Optional[bool] = None
    reverse_a: Optional[float] = None
    reverse_ea_kj: Optional[float] = None
    forward_orders: Dict[str, float] = Field(default_factory=dict)
    reverse_orders: Dict[str, float] = Field(default_factory=dict)
    delta_h_kj: Optional[float] = None
    delta_s_j: Optional[float] = None
    catalyst_species: Optional[str] = None
    catalyst_ea_drop_kj: float = 15.0
    catalyst_gain: float = 0.0
    enzyme_species: Optional[str] = None
    substrate_species: Optional[str] = None
    inhibitor_species: Optional[str] = None
    k_cat: float = 10.0
    km_mol_l: float = 0.05
    ki_mol_l: float = 0.05
    adsorption_k: Dict[str, float] = Field(default_factory=dict)
    adsorption_power: float = 2.0
    quantum_yield: float = 0.5
    light_intensity: float = 1.0
    e0_v: float = 0.0
    n_electrons: int = 1
    exchange_current_a: float = 0.1
    applied_potential_v: float = 0.2
    alpha_transfer: float = 0.5
    auto_balance: bool = True


class SimulateRequest(BaseModel):
    reactions: List[ReactionStepModel]
    initial_concentrations: Dict[str, float]
    reactor_type: ReactorType = "batch_isothermal"
    temperature_k: float = Field(default=298.15, gt=0)
    pressure_bar: float = Field(default=1.0, gt=0)
    volume_l: float = Field(default=1.0, gt=0)
    t_end_s: float = Field(default=60.0, gt=0)
    n_points: int = Field(default=180, ge=10, le=1000)
    coolant_temp_k: float = Field(default=298.15, gt=0)
    ua_w_per_k: float = 0.0
    vessel_heat_capacity_j_k: float = 500.0
    residence_time_s: float = Field(default=50.0, gt=0)
    feed_rate_l_s: float = Field(default=0.01, ge=0)
    feed_concentrations: Dict[str, float] = Field(default_factory=dict)
    feed_temperature_k: float = Field(default=298.15, gt=0)
    custom_thermo: Dict[str, Dict[str, float]] = Field(default_factory=dict)


class SweepRequest(BaseModel):
    simulation: SimulateRequest
    parameter: Literal["temperature_k", "pressure_bar", "residence_time_s", "catalyst_conc"]
    values: List[float]
    target_species: Optional[str] = None


def _to_reactor_config(req: SimulateRequest) -> ReactorConfig:
    steps = [ReactionStep(**s.model_dump()) for s in req.reactions]
    return ReactorConfig(
        reactions=steps,
        initial_concentrations=req.initial_concentrations,
        reactor_type=req.reactor_type,
        temperature_k=req.temperature_k,
        pressure_bar=req.pressure_bar,
        volume_l=req.volume_l,
        t_end_s=req.t_end_s,
        n_points=req.n_points,
        coolant_temp_k=req.coolant_temp_k,
        ua_w_per_k=req.ua_w_per_k,
        vessel_heat_capacity_j_k=req.vessel_heat_capacity_j_k,
        residence_time_s=req.residence_time_s,
        feed_rate_l_s=req.feed_rate_l_s,
        feed_concentrations=req.feed_concentrations,
        feed_temperature_k=req.feed_temperature_k,
        custom_thermo=req.custom_thermo,
    )


# --- Routes ---


@app.get("/")
def index() -> FileResponse:
    idx = STATIC_DIR / "index.html"
    if not idx.exists():
        raise HTTPException(status_code=404, detail="Web UI not found")
    return FileResponse(str(idx))


@app.get("/api/health")
def health() -> Dict[str, Any]:
    return {
        "status": "ok",
        "presets_count": len(PRESETS),
        "thermo_species_count": len(THERMO_DB),
    }


@app.get("/api/presets")
def list_presets() -> Dict[str, Any]:
    return {"presets": [p.to_dict() for p in PRESETS]}


@app.get("/api/presets/{preset_id}")
def get_preset(preset_id: str) -> Dict[str, Any]:
    preset = PRESETS_BY_ID.get(preset_id)
    if not preset:
        raise HTTPException(status_code=404, detail=f"Unknown preset '{preset_id}'")
    return preset.to_dict()


@app.post("/api/parse")
def parse_formula_endpoint(req: ParseRequest) -> Dict[str, Any]:
    try:
        sp = parse_species(req.formula)
        return asdict(sp)
    except FormulaParseError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.post("/api/balance")
def balance_endpoint(req: BalanceRequest) -> Dict[str, Any]:
    try:
        bal = balance_equation(req.equation)
        return {
            "formatted": bal.formatted,
            "reversible": bal.reversible,
            "reactants": [
                {"coefficient": c, "species": sp.canonical, "molar_mass": sp.molar_mass, "charge": sp.charge}
                for c, sp in bal.reactants
            ],
            "products": [
                {"coefficient": c, "species": sp.canonical, "molar_mass": sp.molar_mass, "charge": sp.charge}
                for c, sp in bal.products
            ],
            "atom_balance": bal.atom_balance,
            "charge_balance": bal.charge_balance,
        }
    except (FormulaParseError, BalanceError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.post("/api/thermo")
def thermo_endpoint(req: ThermoRequest) -> Dict[str, Any]:
    try:
        res = analyze_reaction_thermo(
            req.equation,
            temperature_k=req.temperature_k,
            pressure_bar=req.pressure_bar,
            activities=req.activities,
            n_electrons=req.n_electrons,
        )
        return {
            "equation": res.equation,
            "temperature_k": res.temperature_k,
            "pressure_bar": res.pressure_bar,
            "delta_h_298_kj": res.delta_h_298_kj,
            "delta_s_298_j": res.delta_s_298_j,
            "delta_g_298_kj": res.delta_g_298_kj,
            "delta_cp_j": res.delta_cp_j,
            "delta_h_t_kj": res.delta_h_t_kj,
            "delta_s_t_j": res.delta_s_t_j,
            "delta_g_t_kj": res.delta_g_t_kj,
            "delta_g_actual_kj": res.delta_g_actual_kj,
            "reaction_quotient_q": res.reaction_quotient_q,
            "k_eq": res.k_eq,
            "delta_n_gas": res.delta_n_gas,
            "spontaneous_standard": res.spontaneous_standard,
            "spontaneous_actual": res.spontaneous_actual,
            "thermal_character": res.thermal_character,
            "electrochemical_e0_v": res.electrochemical_e0_v,
            "electrochemical_e_v": res.electrochemical_e_v,
            "le_chatelier_notes": res.le_chatelier_notes,
            "species_data": [
                {
                    "stoich_coeff": item.stoich_coeff,
                    "canonical": item.canonical,
                    "name": item.thermo.name,
                    "phase": item.thermo.phase,
                    "dh_f": item.thermo.dh_f,
                    "dg_f": item.thermo.dg_f,
                    "s_0": item.thermo.s_0,
                    "cp": item.thermo.cp,
                    "source": item.thermo.source,
                    "color_hex": item.thermo.color_hex,
                    "hazard": item.thermo.hazard,
                }
                for item in res.species_data
            ],
        }
    except (FormulaParseError, BalanceError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.post("/api/simulate")
def simulate_endpoint(req: SimulateRequest) -> Dict[str, Any]:
    try:
        cfg = _to_reactor_config(req)
        res = simulate_reactor(cfg)
        return asdict(res)
    except (FormulaParseError, BalanceError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.post("/api/sweep")
def sweep_endpoint(req: SweepRequest) -> Dict[str, Any]:
    try:
        cfg = _to_reactor_config(req.simulation)
        return run_parameter_sweep(
            cfg,
            parameter=req.parameter,
            values=req.values,
            target_species=req.target_species,
        )
    except (FormulaParseError, BalanceError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
