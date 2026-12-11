"""Command-line interface for ChemSimLab virtual chemical reaction environment."""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import asdict
from typing import List, Optional

from chemsim.balancer import BalanceError, balance_equation
from chemsim.kinetics import ReactorConfig, simulate_reactor
from chemsim.parser import FormulaParseError
from chemsim.presets import PRESETS, PRESETS_BY_ID
from chemsim.thermo import analyze_reaction_thermo


def _cmd_balance(args: argparse.Namespace) -> int:
    bal = balance_equation(args.equation)
    if args.json:
        print(
            json.dumps(
                {
                    "formatted": bal.formatted,
                    "reversible": bal.reversible,
                    "atom_balance": bal.atom_balance,
                    "charge_balance": bal.charge_balance,
                },
                indent=2,
            )
        )
    else:
        print(f"Balanced : {bal.formatted}")
        print(f"Atoms    : {bal.atom_balance}")
        print(f"Charge   : {bal.charge_balance}")
    return 0


def _cmd_thermo(args: argparse.Namespace) -> int:
    res = analyze_reaction_thermo(
        args.equation,
        temperature_k=args.T,
        pressure_bar=args.P,
    )
    if args.json:
        payload = asdict(res)
        print(json.dumps(payload, indent=2))
    else:
        print(f"Equation   : {res.equation}")
        print(f"Conditions : T = {res.temperature_k:.2f} K, P = {res.pressure_bar:.2f} bar")
        print(f"Delta H(T) : {res.delta_h_t_kj:.3f} kJ/mol ({res.thermal_character})")
        print(f"Delta S(T) : {res.delta_s_t_j:.3f} J/(mol*K)")
        print(f"Delta G(T) : {res.delta_g_t_kj:.3f} kJ/mol")
        print(f"K_eq(T)    : {res.k_eq:.4e}")
        print(f"Spontaneous: {'Yes' if res.spontaneous_standard else 'No'}")
        for note in res.le_chatelier_notes:
            print(f"  - {note}")
    return 0


def _cmd_presets(args: argparse.Namespace) -> int:
    if args.json:
        print(json.dumps([{"id": p.id, "title": p.title, "category": p.category} for p in PRESETS], indent=2))
    else:
        for p in PRESETS:
            print(f"{p.id:<24} | {p.category:<24} | {p.title}")
    return 0


def _cmd_simulate(args: argparse.Namespace) -> int:
    if args.preset not in PRESETS_BY_ID:
        print(f"Unknown preset '{args.preset}'. Run 'chemsim presets' to list options.", file=sys.stderr)
        return 2
    preset = PRESETS_BY_ID[args.preset]
    base = preset.config
    cfg = ReactorConfig(
        reactions=base.reactions,
        initial_concentrations=dict(base.initial_concentrations),
        reactor_type=args.reactor or base.reactor_type,
        temperature_k=args.T if args.T is not None else base.temperature_k,
        pressure_bar=args.P if args.P is not None else base.pressure_bar,
        volume_l=base.volume_l,
        t_end_s=args.t_end if args.t_end is not None else base.t_end_s,
        n_points=base.n_points,
        coolant_temp_k=base.coolant_temp_k,
        ua_w_per_k=base.ua_w_per_k,
        vessel_heat_capacity_j_k=base.vessel_heat_capacity_j_k,
        residence_time_s=base.residence_time_s,
        feed_rate_l_s=base.feed_rate_l_s,
        feed_concentrations=dict(base.feed_concentrations),
        feed_temperature_k=base.feed_temperature_k,
        custom_thermo=base.custom_thermo,
    )
    res = simulate_reactor(cfg)
    if args.json:
        print(json.dumps(asdict(res), indent=2))
    else:
        print(f"Preset   : {preset.title} [{res.reactor_type}]")
        print(f"Equations: {'; '.join(res.compiled_equations)}")
        print(f"Final T  : {res.summary['final_temperature_k']} K (Max {res.safety['max_temperature_k']} K)")
        print(f"Final P  : {res.summary['final_pressure_bar']} bar")
        print(f"Risk     : {res.safety['runaway_risk']}")
        print("Final Concentrations (mol/L):")
        for sp, val in res.summary["final_concentrations"].items():
            conv = res.summary["conversions_pct"].get(sp)
            conv_str = f" (conversion: {conv}%)" if conv is not None else ""
            print(f"  {sp:<16}: {val:.6f}{conv_str}")
    return 0


def _cmd_serve(args: argparse.Namespace) -> int:
    import uvicorn

    uvicorn.run("chemsim.api:app", host=args.host, port=args.port, reload=False)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="chemsim",
        description="ChemSimLab — Universal Virtual Chemical Reaction Environment",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_bal = sub.add_parser("balance", help="Balance any chemical or ionic reaction equation")
    p_bal.add_argument("equation", help="Chemical equation, e.g. 'Fe + O2 -> Fe2O3'")
    p_bal.add_argument("--json", action="store_true", help="Output JSON")
    p_bal.set_defaults(func=_cmd_balance)

    p_th = sub.add_parser("thermo", help="Analyze reaction thermodynamics and equilibrium")
    p_th.add_argument("equation", help="Chemical equation")
    p_th.add_argument("--T", type=float, default=298.15, help="Temperature in Kelvin")
    p_th.add_argument("--P", type=float, default=1.0, help="Pressure in bar")
    p_th.add_argument("--json", action="store_true", help="Output JSON")
    p_th.set_defaults(func=_cmd_thermo)

    p_pre = sub.add_parser("presets", help="List available curated reaction presets")
    p_pre.add_argument("--json", action="store_true", help="Output JSON")
    p_pre.set_defaults(func=_cmd_presets)

    p_sim = sub.add_parser("simulate", help="Simulate a preset reaction system")
    p_sim.add_argument("--preset", required=True, help="Preset ID (see 'chemsim presets')")
    p_sim.add_argument("--T", type=float, default=None, help="Initial temperature (K)")
    p_sim.add_argument("--P", type=float, default=None, help="Initial pressure (bar)")
    p_sim.add_argument("--t-end", type=float, default=None, help="Simulation end time (s)")
    p_sim.add_argument("--reactor", type=str, default=None, help="Override reactor type")
    p_sim.add_argument("--json", action="store_true", help="Output JSON")
    p_sim.set_defaults(func=_cmd_simulate)

    p_srv = sub.add_parser("serve", help="Launch the interactive Virtual Reaction Lab web UI")
    p_srv.add_argument("--host", default="127.0.0.1", help="Bind host")
    p_srv.add_argument("--port", type=int, default=8000, help="Bind port")
    p_srv.set_defaults(func=_cmd_serve)

    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except (FormulaParseError, BalanceError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
