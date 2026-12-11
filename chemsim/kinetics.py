"""Universal multi-physics chemical kinetics, stiff ODE solver, reactor models, and safety diagnostics."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Literal, Optional, Sequence, Tuple

from chemsim.balancer import balance_equation
from chemsim.parser import ParsedSpecies, parse_equation
from chemsim.thermo_db import lookup_species_thermo

R_J = 8.314462618      # J / (mol * K)
R_KJ = 0.008314462618  # kJ / (mol * K)
R_BAR_L = 0.083144626  # bar * L / (mol * K)
KB_OVER_H = 2.083661912e10  # k_B / h in 1/(s*K)
FARADAY = 96485.33212  # C / mol

RateLawType = Literal[
    "mass_action",
    "eyring",
    "michaelis_menten",
    "langmuir_hinshelwood",
    "photochemical",
    "electrochemical",
]

ReactorType = Literal[
    "batch_isothermal",
    "batch_adiabatic",
    "batch_jacketed",
    "cstr",
    "pfr",
    "semi_batch",
]


@dataclass
class ReactionStep:
    """Definition of a single chemical reaction step inside a reaction network."""

    equation: str
    rate_law: RateLawType = "mass_action"
    # Arrhenius / Eyring parameters
    pre_exp_a: float = 1.0e5          # A (units depend on order; s^-1 or L/(mol*s) etc.)
    ea_kj: float = 45.0               # Activation energy (kJ/mol)
    temp_exponent_n: float = 0.0      # Modified Arrhenius T^n exponent
    delta_h_ddagger_kj: float = 45.0  # Eyring enthalpy of activation (kJ/mol)
    delta_s_ddagger_j: float = -40.0  # Eyring entropy of activation (J/(mol*K))
    # Reversibility
    reversible: Optional[bool] = None # None = infer from arrow (<=> vs ->)
    reverse_a: Optional[float] = None # Optional explicit reverse A_r; else thermo K_eq coupling
    reverse_ea_kj: Optional[float] = None
    # Reaction orders (default: stoichiometry of reactants/products)
    forward_orders: Dict[str, float] = field(default_factory=dict)
    reverse_orders: Dict[str, float] = field(default_factory=dict)
    # Optional thermochemistry override for this reaction (kJ/mol, J/(mol*K))
    delta_h_kj: Optional[float] = None
    delta_s_j: Optional[float] = None
    # Catalyst parameters
    catalyst_species: Optional[str] = None
    catalyst_ea_drop_kj: float = 15.0  # Max Ea reduction when catalyst >= 0.01 M
    catalyst_gain: float = 0.0         # Linear rate multiplier per mol/L catalyst
    # Michaelis-Menten parameters (rate = k_cat * [E] * [S] / (Km*(1+[I]/Ki) + [S]))
    enzyme_species: Optional[str] = None
    substrate_species: Optional[str] = None
    inhibitor_species: Optional[str] = None
    k_cat: float = 10.0
    km_mol_l: float = 0.05
    ki_mol_l: float = 0.05
    # Langmuir-Hinshelwood adsorption constants {species: K_ads}
    adsorption_k: Dict[str, float] = field(default_factory=dict)
    adsorption_power: float = 2.0
    # Photochemical parameters
    quantum_yield: float = 0.5
    light_intensity: float = 1.0      # relative photon flux (0..10)
    # Electrochemical Butler-Volmer parameters
    e0_v: float = 0.0
    n_electrons: int = 1
    exchange_current_a: float = 0.1
    applied_potential_v: float = 0.2
    alpha_transfer: float = 0.5
    # Auto-balance toggle (True for real chemistry, False for abstract e.g. X + 2Y -> 3Y)
    auto_balance: bool = True


@dataclass
class ReactorConfig:
    """Configuration for the virtual chemical reactor environment."""

    reactions: List[ReactionStep]
    initial_concentrations: Dict[str, float]  # mol/L
    reactor_type: ReactorType = "batch_isothermal"
    temperature_k: float = 298.15
    pressure_bar: float = 1.0
    volume_l: float = 1.0
    t_end_s: float = 100.0
    n_points: int = 200
    # Heat transfer (for batch_jacketed / non-isothermal CSTR)
    coolant_temp_k: float = 298.15
    ua_w_per_k: float = 0.0           # Overall heat transfer coeff * area (W/K)
    vessel_heat_capacity_j_k: float = 500.0
    # Flow / Semi-batch parameters
    residence_time_s: float = 50.0    # tau = V / F for CSTR
    feed_rate_l_s: float = 0.01       # volumetric feed rate for semi-batch (L/s)
    feed_concentrations: Dict[str, float] = field(default_factory=dict)
    feed_temperature_k: float = 298.15
    # Custom species thermochemistry overrides {species: {"dh_f": ..., "s_0": ..., "cp": ...}}
    custom_thermo: Dict[str, Dict[str, float]] = field(default_factory=dict)
    # Solver tolerances
    rtol: float = 1e-6
    atol: float = 1e-9
    max_steps: int = 25000


@dataclass
class CompiledStep:
    step: ReactionStep
    reactants: List[Tuple[float, str]]
    products: List[Tuple[float, str]]
    net_stoich: Dict[str, float]
    reversible: bool
    delta_h_kj: float
    delta_s_j: float
    delta_n_gas: float


@dataclass
class SimulationResult:
    species: List[str]
    times_s: List[float]
    concentrations: Dict[str, List[float]]
    temperatures_k: List[float]
    pressures_bar: List[float]
    ph_series: Optional[List[float]]
    cell_potential_v: Optional[List[float]]
    rates: List[Dict[str, float]]
    reactor_type: str
    compiled_equations: List[str]
    summary: Dict[str, object]
    safety: Dict[str, object]


def _species_key(sp: ParsedSpecies) -> str:
    return sp.canonical


def _compile_reaction_network(
    steps: List[ReactionStep],
    custom_thermo: Dict[str, Dict[str, float]],
) -> Tuple[List[str], List[CompiledStep], Dict[str, object]]:
    """Parse, optionally balance, and extract thermochemical metadata for all species & steps."""
    compiled: List[CompiledStep] = []
    species_meta: Dict[str, ParsedSpecies] = {}
    species_order: List[str] = []

    def _add_sp(sp: ParsedSpecies) -> str:
        k = _species_key(sp)
        if k not in species_meta:
            species_meta[k] = sp
            species_order.append(k)
        return k

    for step in steps:
        parsed = parse_equation(step.equation, allow_abstract=True)
        is_rev = parsed.reversible if step.reversible is None else step.reversible

        # Try strict stoichiometry balancing when auto_balance is enabled and all species look real
        used_balanced = False
        r_terms: List[Tuple[float, ParsedSpecies]] = []
        p_terms: List[Tuple[float, ParsedSpecies]] = []

        if step.auto_balance:
            try:
                bal = balance_equation(step.equation)
                r_terms = [(float(c), sp) for c, sp in bal.reactants]
                p_terms = [(float(c), sp) for c, sp in bal.products]
                used_balanced = True
            except Exception:
                # Fall back to user-supplied coefficients (e.g., abstract species A -> B or already custom coefficients)
                used_balanced = False

        if not used_balanced:
            r_terms = [(t.coefficient, t.species) for t in parsed.reactants]
            p_terms = [(t.coefficient, t.species) for t in parsed.products]

        r_list: List[Tuple[float, str]] = []
        p_list: List[Tuple[float, str]] = []
        net_stoich: Dict[str, float] = {}

        for coeff, sp in r_terms:
            k = _add_sp(sp)
            r_list.append((coeff, k))
            net_stoich[k] = net_stoich.get(k, 0.0) - coeff

        for coeff, sp in p_terms:
            k = _add_sp(sp)
            p_list.append((coeff, k))
            net_stoich[k] = net_stoich.get(k, 0.0) + coeff

        # Reaction enthalpy and entropy
        dh_sum = 0.0
        ds_sum = 0.0
        dn_gas = 0.0
        for k, nu in net_stoich.items():
            sp = species_meta[k]
            th = lookup_species_thermo(
                sp.formula, phase=sp.phase, atom_counts=sp.atoms, charge=sp.charge
            )
            ov = custom_thermo.get(k) or custom_thermo.get(sp.formula)
            dh_i = float(ov["dh_f"]) if ov and "dh_f" in ov else th.dh_f
            s_i = float(ov["s_0"]) if ov and "s_0" in ov else th.s_0
            dh_sum += nu * dh_i
            ds_sum += nu * s_i
            if th.phase == "g":
                dn_gas += nu

        dh_rxn = step.delta_h_kj if step.delta_h_kj is not None else dh_sum
        ds_rxn = step.delta_s_j if step.delta_s_j is not None else ds_sum

        compiled.append(
            CompiledStep(
                step=step,
                reactants=r_list,
                products=p_list,
                net_stoich=net_stoich,
                reversible=is_rev,
                delta_h_kj=dh_rxn,
                delta_s_j=ds_rxn,
                delta_n_gas=dn_gas,
            )
        )

    return species_order, compiled, species_meta


def _resolve_species_lookup_name(
    name: str, species_order: Sequence[str]
) -> Optional[str]:
    """Match a user-supplied species key (e.g., 'NH3' or 'NH3(g)') to compiled species."""
    if name in species_order:
        return name
    for k in species_order:
        if k.split("(")[0] == name:
            return k
    return None


def _compute_step_rate(
    cs: CompiledStep,
    conc: Dict[str, float],
    temp_k: float,
    species_order: Sequence[str],
) -> float:
    """Compute net reaction rate r (mol/(L*s)) for a single reaction step."""
    st = cs.step
    T = max(1.0, temp_k)

    if st.rate_law == "mass_action":
        # Catalyst activation energy lowering
        ea_eff = st.ea_kj
        cat_mult = 1.0
        if st.catalyst_species:
            cat_key = _resolve_species_lookup_name(st.catalyst_species, species_order)
            c_cat = max(0.0, conc.get(cat_key, 0.0)) if cat_key else 0.0
            if c_cat > 0.0:
                frac = c_cat / (c_cat + 0.005)
                ea_eff = max(0.0, st.ea_kj - st.catalyst_ea_drop_kj * frac)
                cat_mult = 1.0 + st.catalyst_gain * c_cat

        exponent_f = max(-700.0, min(700.0, -(ea_eff * 1000.0) / (R_J * T)))
        kf = st.pre_exp_a * ((T / 298.15) ** st.temp_exponent_n) * math.exp(exponent_f) * cat_mult

        rf = kf
        for coeff, sp_k in cs.reactants:
            order = st.forward_orders.get(sp_k, st.forward_orders.get(sp_k.split("(")[0], coeff))
            c_val = max(0.0, conc.get(sp_k, 0.0))
            if order != 0.0:
                rf *= (c_val ** order) if c_val > 0.0 else 0.0

        rr = 0.0
        if cs.reversible:
            if st.reverse_a is not None and st.reverse_ea_kj is not None:
                exp_r = max(-700.0, min(700.0, -(st.reverse_ea_kj * 1000.0) / (R_J * T)))
                kr = st.reverse_a * math.exp(exp_r) * cat_mult
            else:
                # Thermodynamic consistency: K_eq(T) = exp(-DeltaG(T)/RT)
                # Convert concentration-based K_c for gas/liquid consistency
                dg_t_j = cs.delta_h_kj * 1000.0 - T * cs.delta_s_j
                ln_keq = max(-700.0, min(700.0, -dg_t_j / (R_J * T)))
                k_eq = math.exp(ln_keq)
                # Adjust standard state 1 bar -> 1 mol/L via (R*T)^(-dn_gas)
                k_c = k_eq * ((R_BAR_L * T) ** (-cs.delta_n_gas)) if cs.delta_n_gas != 0 else k_eq
                kr = kf / max(1e-300, min(1e300, k_c))

            rr = kr
            for coeff, sp_k in cs.products:
                order = st.reverse_orders.get(sp_k, st.reverse_orders.get(sp_k.split("(")[0], coeff))
                c_val = max(0.0, conc.get(sp_k, 0.0))
                if order != 0.0:
                    rr *= (c_val ** order) if c_val > 0.0 else 0.0

        return rf - rr

    if st.rate_law == "eyring":
        ln_k = (
            math.log(KB_OVER_H * T)
            + (st.delta_s_ddagger_j / R_J)
            - (st.delta_h_ddagger_kj * 1000.0) / (R_J * T)
        )
        kf = math.exp(max(-700.0, min(700.0, ln_k)))
        rf = kf
        for coeff, sp_k in cs.reactants:
            order = st.forward_orders.get(sp_k, coeff)
            c_val = max(0.0, conc.get(sp_k, 0.0))
            rf *= (c_val ** order) if c_val > 0.0 else 0.0
        rr = 0.0
        if cs.reversible:
            dg_t_j = cs.delta_h_kj * 1000.0 - T * cs.delta_s_j
            k_eq = math.exp(max(-700.0, min(700.0, -dg_t_j / (R_J * T))))
            kr = kf / max(1e-300, k_eq)
            rr = kr
            for coeff, sp_k in cs.products:
                order = st.reverse_orders.get(sp_k, coeff)
                c_val = max(0.0, conc.get(sp_k, 0.0))
                rr *= (c_val ** order) if c_val > 0.0 else 0.0
        return rf - rr

    if st.rate_law == "michaelis_menten":
        sub_k = (
            _resolve_species_lookup_name(st.substrate_species, species_order)
            if st.substrate_species
            else cs.reactants[0][1]
        )
        enz_k = (
            _resolve_species_lookup_name(st.enzyme_species, species_order)
            if st.enzyme_species
            else None
        )
        inh_k = (
            _resolve_species_lookup_name(st.inhibitor_species, species_order)
            if st.inhibitor_species
            else None
        )
        s_conc = max(0.0, conc.get(sub_k, 0.0)) if sub_k else 0.0
        e_conc = max(0.0, conc.get(enz_k, 0.0)) if enz_k else 0.01
        i_conc = max(0.0, conc.get(inh_k, 0.0)) if inh_k else 0.0
        km_eff = st.km_mol_l * (1.0 + i_conc / max(1e-12, st.ki_mol_l))
        # Temperature scaling around 310 K (with thermal denaturation damping > 330 K)
        t_factor = math.exp(max(-20.0, min(20.0, -(st.ea_kj * 1000.0 / R_J) * (1.0 / T - 1.0 / 298.15))))
        denature = 1.0 / (1.0 + math.exp(max(-50.0, min(50.0, 0.25 * (T - 333.15)))))
        return st.k_cat * t_factor * denature * e_conc * s_conc / (km_eff + s_conc + 1e-18)

    if st.rate_law == "langmuir_hinshelwood":
        exp_f = max(-700.0, min(700.0, -(st.ea_kj * 1000.0) / (R_J * T)))
        kf = st.pre_exp_a * math.exp(exp_f)
        denom = 1.0
        for sp_name, k_ads in st.adsorption_k.items():
            sk = _resolve_species_lookup_name(sp_name, species_order)
            if sk:
                denom += k_ads * max(0.0, conc.get(sk, 0.0))
        num = kf
        for coeff, sp_k in cs.reactants:
            k_ads = st.adsorption_k.get(sp_k, st.adsorption_k.get(sp_k.split("(")[0], 1.0))
            c_val = max(0.0, conc.get(sp_k, 0.0))
            num *= (k_ads * c_val) ** coeff if c_val > 0.0 else 0.0
        return num / (denom ** st.adsorption_power)

    if st.rate_law == "photochemical":
        # Rate proportional to photon flux * quantum yield * primary absorber concentration
        k_photo = st.quantum_yield * st.light_intensity * st.pre_exp_a
        rf = k_photo
        for coeff, sp_k in cs.reactants:
            c_val = max(0.0, conc.get(sp_k, 0.0))
            rf *= (c_val ** coeff) if c_val > 0.0 else 0.0
        return rf

    if st.rate_law == "electrochemical":
        # Nernst + Butler-Volmer kinetics
        q_val = 1.0
        for coeff, sp_k in cs.reactants:
            c_val = max(1e-12, conc.get(sp_k, 0.0))
            q_val /= c_val ** coeff
        for coeff, sp_k in cs.products:
            c_val = max(1e-12, conc.get(sp_k, 0.0))
            q_val *= c_val ** coeff
        e_nernst = st.e0_v - (R_J * T / (st.n_electrons * FARADAY)) * math.log(max(1e-30, q_val))
        eta = st.applied_potential_v - e_nernst
        f_const = st.n_electrons * FARADAY / (R_J * T)
        anodic = math.exp(max(-40.0, min(40.0, st.alpha_transfer * f_const * eta)))
        cathodic = math.exp(max(-40.0, min(40.0, -(1.0 - st.alpha_transfer) * f_const * eta)))
        # Limit current by reactant availability when reactants are depleted
        r_avail = 1.0
        for _, sp_k in cs.reactants:
            c_val = max(0.0, conc.get(sp_k, 0.0))
            r_avail = min(r_avail, c_val / (c_val + 1e-4))
        return (st.exchange_current_a / (st.n_electrons * FARADAY)) * (anodic - cathodic) * r_avail

    raise ValueError(f"Unsupported rate law: {st.rate_law}")


def _solve_linear_system(a_mat: List[List[float]], b_vec: List[float]) -> List[float]:
    """Dense Gaussian elimination with partial pivoting for small ODE Jacobians."""
    n = len(b_vec)
    a = [row[:] for row in a_mat]
    b = b_vec[:]

    for col in range(n):
        piv = col
        max_val = abs(a[col][col])
        for row in range(col + 1, n):
            if abs(a[row][col]) > max_val:
                max_val = abs(a[row][col])
                piv = row
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
            b[col], b[piv] = b[piv], b[col]

        diag = a[col][col]
        if abs(diag) < 1e-18:
            diag = 1e-18 if diag >= 0 else -1e-18
        inv_diag = 1.0 / diag
        for row in range(col + 1, n):
            factor = a[row][col] * inv_diag
            if factor != 0.0:
                a[row][col] = 0.0
                for j in range(col + 1, n):
                    a[row][j] -= factor * a[col][j]
                b[row] -= factor * b[col]

    x = [0.0] * n
    for row in range(n - 1, -1, -1):
        s = b[row]
        for j in range(row + 1, n):
            s -= a[row][j] * x[j]
        diag = a[row][row]
        if abs(diag) < 1e-18:
            diag = 1e-18 if diag >= 0 else -1e-18
        x[row] = s / diag
    return x


def _solve_ros2(
    rhs: Callable[[float, List[float]], List[float]],
    y0: List[float],
    t_eval: List[float],
    rtol: float = 1e-6,
    atol: float = 1e-9,
    max_steps: int = 25000,
    non_negative_indices: Optional[set[int]] = None,
) -> List[List[float]]:
    """
    L-stable 2nd-order Rosenbrock (ROS2) adaptive ODE solver.
    Handles stiff chemical kinetics (fast equilibria, combustion, enzymatic, oscillating)
    reliably in pure Python.
    """
    gamma = 1.0 - 1.0 / math.sqrt(2.0)
    n = len(y0)
    t_end = t_eval[-1]
    t = t_eval[0]
    y = y0[:]
    nn = non_negative_indices or set()

    if t_end <= t:
        return [y0[:] for _ in t_eval]

    results: List[List[float]] = [y0[:]]
    next_eval_idx = 1

    # Initial step size guess
    f0 = rhs(t, y)
    norm_f = max((abs(f0[i]) / (atol + rtol * max(1.0, abs(y[i])))) for i in range(n))
    h = min((t_end - t) / 20.0, 0.01 / max(1e-6, norm_f))
    h = max(h, (t_end - t) * 1e-7)

    steps = 0
    while t < t_end and next_eval_idx < len(t_eval):
        if steps >= max_steps:
            # Pad remaining evaluation points with current state if max_steps hit
            while next_eval_idx < len(t_eval):
                results.append(y[:])
                next_eval_idx += 1
            break

        if t + h > t_end:
            h = t_end - t

        f0 = rhs(t, y)

        # Numerical Jacobian J = df/dy and df/dt
        jac = [[0.0] * n for _ in range(n)]
        for j in range(n):
            eps = 1e-7 * max(1.0, abs(y[j]))
            y_pert = y[:]
            y_pert[j] += eps
            f_pert = rhs(t, y_pert)
            inv_eps = 1.0 / eps
            for i in range(n):
                jac[i][j] = (f_pert[i] - f0[i]) * inv_eps

        eps_t = 1e-7 * max(1.0, abs(t))
        ft_pert = rhs(t + eps_t, y)
        f_t = [(ft_pert[i] - f0[i]) / eps_t for i in range(n)]

        # M = I - h * gamma * J
        m_mat = [
            [(1.0 if i == j else 0.0) - h * gamma * jac[i][j] for j in range(n)]
            for i in range(n)
        ]

        rhs1 = [f0[i] + h * gamma * f_t[i] for i in range(n)]
        k1 = _solve_linear_system(m_mat, rhs1)

        y_stage = [y[i] + h * k1[i] for i in range(n)]
        for idx in nn:
            if y_stage[idx] < 0.0:
                y_stage[idx] = 0.0
        f1 = rhs(t + h, y_stage)

        rhs2 = [f1[i] - 2.0 * k1[i] - h * gamma * f_t[i] for i in range(n)]
        k2 = _solve_linear_system(m_mat, rhs2)

        y_new = [y[i] + h * (1.5 * k1[i] + 0.5 * k2[i]) for i in range(n)]
        # Error estimate: 0.5 * h * (k1 + k2)
        err_norm = 0.0
        for i in range(n):
            err_i = 0.5 * h * (k1[i] + k2[i])
            scale = atol + rtol * max(abs(y[i]), abs(y_new[i]))
            ratio = abs(err_i) / scale
            if ratio > err_norm:
                err_norm = ratio

        # Reject if step causes massive non-physical negative overshoot on concentrations
        neg_violation = any(y_new[idx] < -10.0 * atol - 0.01 * max(1e-6, y[idx]) for idx in nn)

        steps += 1
        if (err_norm <= 1.0 and not neg_violation) or h <= (t_end - t_eval[0]) * 1e-11:
            t_prev = t
            y_prev = y[:]
            t = t + h
            for idx in nn:
                if y_new[idx] < 0.0:
                    y_new[idx] = 0.0
            y = y_new

            # Linearly interpolate any requested output points in (t_prev, t]
            while next_eval_idx < len(t_eval) and t_eval[next_eval_idx] <= t + 1e-12:
                tq = t_eval[next_eval_idx]
                alpha = (tq - t_prev) / max(1e-15, t - t_prev)
                alpha = max(0.0, min(1.0, alpha))
                y_interp = [
                    y_prev[i] + alpha * (y[i] - y_prev[i]) for i in range(n)
                ]
                results.append(y_interp)
                next_eval_idx += 1

            # Step growth
            fac = 0.9 * (max(err_norm, 1e-4) ** -0.5)
            h *= min(3.0, max(0.5, fac))
        else:
            fac = 0.9 * (max(err_norm, 1.5) ** -0.5)
            h *= max(0.1, min(0.5, fac))

    return results


def _estimate_ph(conc: Dict[str, float]) -> Optional[float]:
    """Compute pH when aqueous H+ or OH- is actively tracked."""
    h_key = next((k for k in conc if k.split("(")[0] == "H+"), None)
    oh_key = next((k for k in conc if k.split("(")[0] == "OH-"), None)
    if h_key is None and oh_key is None:
        return None
    h_c = max(0.0, conc.get(h_key, 0.0)) if h_key else 0.0
    oh_c = max(0.0, conc.get(oh_key, 0.0)) if oh_key else 0.0
    # Water auto-ionization baseline Kw = 1e-14
    net = h_c - oh_c
    if net >= 0:
        h_eff = 0.5 * (net + math.sqrt(net * net + 4.0e-14))
    else:
        oh_eff = 0.5 * (-net + math.sqrt(net * net + 4.0e-14))
        h_eff = 1.0e-14 / max(1e-16, oh_eff)
    return round(max(0.0, min(14.0, -math.log10(max(1e-16, h_eff)))), 3)


def simulate_reactor(config: ReactorConfig) -> SimulationResult:
    """Run a full chemical reaction simulation for any reaction network and reactor mode."""
    if not config.reactions:
        raise ValueError("At least one reaction step is required.")
    if config.t_end_s <= 0:
        raise ValueError("Simulation duration t_end_s must be > 0.")
    if config.temperature_k <= 0:
        raise ValueError("Initial temperature must be > 0 K.")
    if config.volume_l <= 0:
        raise ValueError("Reactor volume must be > 0 L.")

    species_order, compiled, species_meta = _compile_reaction_network(
        config.reactions, config.custom_thermo
    )
    n_sp = len(species_order)

    # Map initial and feed concentrations cleanly (support "NH3" or "NH3(g)")
    c0 = [0.0] * n_sp
    c_feed = [0.0] * n_sp
    for i, sp_k in enumerate(species_order):
        bare = sp_k.split("(")[0]
        c0[i] = float(
            config.initial_concentrations.get(
                sp_k, config.initial_concentrations.get(bare, 0.0)
            )
        )
        c_feed[i] = float(
            config.feed_concentrations.get(
                sp_k, config.feed_concentrations.get(bare, 0.0)
            )
        )

    # Heat capacities (J / (mol * K)) per species
    cp_list: List[float] = []
    gas_flags: List[bool] = []
    for sp_k in species_order:
        sp = species_meta[sp_k]
        th = lookup_species_thermo(
            sp.formula, phase=sp.phase, atom_counts=sp.atoms, charge=sp.charge
        )
        ov = config.custom_thermo.get(sp_k) or config.custom_thermo.get(sp.formula)
        cp_val = float(ov["cp"]) if ov and "cp" in ov else th.cp
        cp_list.append(max(5.0, cp_val))
        gas_flags.append(th.phase == "g")

    is_isothermal = config.reactor_type in {"batch_isothermal", "pfr"}
    is_cstr = config.reactor_type == "cstr"
    is_semi_batch = config.reactor_type == "semi_batch"
    ua = 0.0 if config.reactor_type == "batch_adiabatic" else config.ua_w_per_k

    # State vector:
    # For standard batch/CSTR/PFR: [C_0, ..., C_{n-1}, T]
    # For semi-batch: [N_0, ..., N_{n-1}, T] where N_i = moles, V(t) = V0 + F*t
    y0 = [c0[i] * config.volume_l if is_semi_batch else c0[i] for i in range(n_sp)]
    y0.append(config.temperature_k)

    non_neg = set(range(n_sp + 1))

    def _ode_rhs(t: float, y: List[float]) -> List[float]:
        vol = config.volume_l + config.feed_rate_l_s * t if is_semi_batch else config.volume_l
        temp = max(50.0, min(6000.0, y[n_sp]))

        conc = {
            species_order[i]: max(0.0, (y[i] / vol) if is_semi_batch else y[i])
            for i in range(n_sp)
        }

        step_rates = [_compute_step_rate(cs, conc, temp, species_order) for cs in compiled]

        # Reaction source terms (mol/(L*s))
        r_spec = [0.0] * n_sp
        q_gen_w_per_l = 0.0  # Heat generation W/L (J/(L*s))
        for cs, r_val in zip(compiled, step_rates):
            q_gen_w_per_l += (-cs.delta_h_kj * 1000.0) * r_val
            for i, sp_k in enumerate(species_order):
                nu = cs.net_stoich.get(sp_k, 0.0)
                if nu != 0.0:
                    r_spec[i] += nu * r_val

        dy = [0.0] * (n_sp + 1)
        if is_semi_batch:
            for i in range(n_sp):
                dy[i] = config.feed_rate_l_s * c_feed[i] + vol * r_spec[i]
        elif is_cstr:
            inv_tau = 1.0 / max(1e-6, config.residence_time_s)
            for i in range(n_sp):
                dy[i] = inv_tau * (c_feed[i] - max(0.0, y[i])) + r_spec[i]
        else:
            for i in range(n_sp):
                dy[i] = r_spec[i]

        if is_isothermal:
            dy[n_sp] = 0.0
        else:
            # Thermal capacitance in J/K
            mixture_cp = sum(
                max(0.0, conc[species_order[i]]) * cp_list[i] * vol for i in range(n_sp)
            )
            total_cp = max(100.0, mixture_cp + config.vessel_heat_capacity_j_k)
            q_total_w = q_gen_w_per_l * vol + ua * (config.coolant_temp_k - temp)
            if is_cstr:
                flow_l_s = vol / max(1e-6, config.residence_time_s)
                feed_cp_l_s = sum(c_feed[i] * cp_list[i] for i in range(n_sp)) * flow_l_s
                q_total_w += max(20.0, feed_cp_l_s) * (config.feed_temperature_k - temp)
            elif is_semi_batch:
                feed_cp_l_s = sum(c_feed[i] * cp_list[i] for i in range(n_sp)) * config.feed_rate_l_s
                q_total_w += max(10.0, feed_cp_l_s) * (config.feed_temperature_k - temp)
            dy[n_sp] = q_total_w / total_cp

        return dy

    n_pts = max(10, min(1000, config.n_points))
    t_eval = [config.t_end_s * i / (n_pts - 1) for i in range(n_pts)]
    sol = _solve_ros2(
        _ode_rhs,
        y0,
        t_eval,
        rtol=config.rtol,
        atol=config.atol,
        max_steps=config.max_steps,
        non_negative_indices=non_neg,
    )

    conc_series: Dict[str, List[float]] = {k: [] for k in species_order}
    temps: List[float] = []
    pressures: List[float] = []
    ph_list: List[Optional[float]] = []
    e_cell_list: List[Optional[float]] = []
    rate_series: List[Dict[str, float]] = []

    # Initial gas moles for ideal gas pressure scaling
    init_gas_c = sum(c0[i] for i in range(n_sp) if gas_flags[i])
    has_electrochem = any(cs.step.rate_law == "electrochemical" for cs in compiled)

    for idx, t in enumerate(t_eval):
        state = sol[idx]
        vol = config.volume_l + config.feed_rate_l_s * t if is_semi_batch else config.volume_l
        temp = state[n_sp]
        temps.append(round(temp, 3))

        c_map: Dict[str, float] = {}
        for i, sp_k in enumerate(species_order):
            c_val = max(0.0, (state[i] / vol) if is_semi_batch else state[i])
            conc_series[sp_k].append(round(c_val, 8))
            c_map[sp_k] = c_val

        # Pressure computation (ideal gas pressure scaling + baseline pressure)
        gas_c = sum(c_map[species_order[i]] for i in range(n_sp) if gas_flags[i])
        if init_gas_c > 1e-9:
            p_val = config.pressure_bar * (gas_c / init_gas_c) * (temp / config.temperature_k)
        elif gas_c > 1e-9:
            p_val = config.pressure_bar + gas_c * R_BAR_L * temp
        else:
            p_val = config.pressure_bar * (temp / config.temperature_k)
        pressures.append(round(p_val, 4))

        ph_list.append(_estimate_ph(c_map))

        if has_electrochem:
            ec_step = next(cs for cs in compiled if cs.step.rate_law == "electrochemical")
            q_val = 1.0
            for coeff, sp_k in ec_step.reactants:
                q_val /= max(1e-12, c_map.get(sp_k, 0.0)) ** coeff
            for coeff, sp_k in ec_step.products:
                q_val *= max(1e-12, c_map.get(sp_k, 0.0)) ** coeff
            e_nernst = ec_step.step.e0_v - (
                R_J * temp / (ec_step.step.n_electrons * FARADAY)
            ) * math.log(max(1e-30, q_val))
            e_cell_list.append(round(e_nernst, 4))

        step_r_dict = {
            f"R{j + 1}": round(_compute_step_rate(cs, c_map, temp, species_order), 8)
            for j, cs in enumerate(compiled)
        }
        rate_series.append(step_r_dict)

    # Compute conversions, limiting reagent, selectivity, and mass-balance invariant
    conversions: Dict[str, float] = {}
    for i, sp_k in enumerate(species_order):
        if c0[i] > 1e-9:
            c_final = conc_series[sp_k][-1]
            if c_final < c0[i]:
                conversions[sp_k] = round(100.0 * (c0[i] - c_final) / c0[i], 2)

    # Atomic conservation verification (for closed batch reactors with real IUPAC chemical species)
    from chemsim.elements import ELEMENTS

    is_real_chemistry = all(
        cs.step.auto_balance for cs in compiled
    ) and all(
        el in ELEMENTS for sp_k in species_order for el in species_meta[sp_k].atoms
    )
    max_atom_drift_pct = 0.0
    if is_real_chemistry and config.reactor_type in {"batch_isothermal", "batch_adiabatic", "batch_jacketed"}:
        init_atoms: Dict[str, float] = {}
        final_atoms: Dict[str, float] = {}
        for i, sp_k in enumerate(species_order):
            sp = species_meta[sp_k]
            for el, cnt in sp.atoms.items():
                init_atoms[el] = init_atoms.get(el, 0.0) + cnt * c0[i]
                final_atoms[el] = final_atoms.get(el, 0.0) + cnt * conc_series[sp_k][-1]
        for el, init_val in init_atoms.items():
            if init_val > 1e-9:
                drift = abs(final_atoms.get(el, 0.0) - init_val) / init_val * 100.0
                max_atom_drift_pct = max(max_atom_drift_pct, drift)

    # Safety & Hazard Diagnostics
    t_max = max(temps)
    p_max = max(pressures)
    dt_rise = t_max - config.temperature_k
    max_rate = max((abs(r) for row in rate_series for r in row.values()), default=0.0)
    hazards = sorted({
        h
        for sp_k in species_order
        for h in [
            lookup_species_thermo(
                species_meta[sp_k].formula,
                phase=species_meta[sp_k].phase,
                atom_counts=species_meta[sp_k].atoms,
                charge=species_meta[sp_k].charge,
            ).hazard
        ]
        if h
    })

    if dt_rise > 200.0 or p_max > max(5.0, 3.0 * config.pressure_bar):
        runaway_risk = "CRITICAL"
    elif dt_rise > 75.0 or p_max > max(3.0, 2.0 * config.pressure_bar):
        runaway_risk = "HIGH"
    elif dt_rise > 20.0:
        runaway_risk = "MODERATE"
    else:
        runaway_risk = "LOW"

    compiled_eqs = []
    for cs in compiled:
        arrow = " <=> " if cs.reversible else " -> "
        lhs = " + ".join((f"{int(c) if c == int(c) else c} " if c != 1 else "") + k for c, k in cs.reactants)
        rhs = " + ".join((f"{int(c) if c == int(c) else c} " if c != 1 else "") + k for c, k in cs.products)
        compiled_eqs.append(f"{lhs}{arrow}{rhs}")

    return SimulationResult(
        species=species_order,
        times_s=[round(t, 4) for t in t_eval],
        concentrations=conc_series,
        temperatures_k=temps,
        pressures_bar=pressures,
        ph_series=ph_list if any(p is not None for p in ph_list) else None,
        cell_potential_v=e_cell_list if e_cell_list else None,
        rates=rate_series,
        reactor_type=config.reactor_type,
        compiled_equations=compiled_eqs,
        summary={
            "final_concentrations": {k: conc_series[k][-1] for k in species_order},
            "conversions_pct": conversions,
            "final_temperature_k": temps[-1],
            "final_pressure_bar": pressures[-1],
            "mass_balance_drift_pct": round(max_atom_drift_pct, 6),
            "peak_reaction_rate_mol_l_s": round(max_rate, 6),
        },
        safety={
            "runaway_risk": runaway_risk,
            "max_temperature_k": round(t_max, 2),
            "adiabatic_temp_rise_k": round(dt_rise, 2),
            "max_pressure_bar": round(p_max, 3),
            "species_hazards": hazards,
        },
    )


def run_parameter_sweep(
    base_config: ReactorConfig,
    parameter: Literal["temperature_k", "pressure_bar", "residence_time_s", "catalyst_conc"],
    values: List[float],
    target_species: Optional[str] = None,
) -> Dict[str, object]:
    """Sweep a reactor parameter across a range of values and track conversion & final composition."""
    sweep_points: List[Dict[str, object]] = []
    for val in values:
        init_c = dict(base_config.initial_concentrations)
        if parameter == "pressure_bar" and base_config.pressure_bar > 0:
            p_ratio = val / base_config.pressure_bar
            for sp_name, conc_val in list(init_c.items()):
                sp_parsed = parse_equation(f"{sp_name} -> {sp_name}", allow_abstract=True).reactants[0].species
                th = lookup_species_thermo(
                    sp_parsed.formula, phase=sp_parsed.phase, atom_counts=sp_parsed.atoms, charge=sp_parsed.charge
                )
                if th.phase == "g":
                    init_c[sp_name] = conc_val * p_ratio

        cfg = ReactorConfig(
            reactions=base_config.reactions,
            initial_concentrations=init_c,
            reactor_type=base_config.reactor_type,
            temperature_k=val if parameter == "temperature_k" else base_config.temperature_k,
            pressure_bar=val if parameter == "pressure_bar" else base_config.pressure_bar,
            volume_l=base_config.volume_l,
            t_end_s=base_config.t_end_s,
            n_points=80,
            coolant_temp_k=val if parameter == "temperature_k" else base_config.coolant_temp_k,
            ua_w_per_k=base_config.ua_w_per_k,
            vessel_heat_capacity_j_k=base_config.vessel_heat_capacity_j_k,
            residence_time_s=val if parameter == "residence_time_s" else base_config.residence_time_s,
            feed_rate_l_s=base_config.feed_rate_l_s,
            feed_concentrations=dict(base_config.feed_concentrations),
            feed_temperature_k=base_config.feed_temperature_k,
            custom_thermo=base_config.custom_thermo,
        )
        if parameter == "catalyst_conc":
            for r in cfg.reactions:
                if r.catalyst_species:
                    cfg.initial_concentrations[r.catalyst_species] = val

        res = simulate_reactor(cfg)
        sweep_points.append(
            {
                "value": val,
                "final_concentrations": res.summary["final_concentrations"],
                "conversions_pct": res.summary["conversions_pct"],
                "max_temperature_k": res.safety["max_temperature_k"],
                "target_final": (
                    res.summary["final_concentrations"].get(target_species)
                    if target_species
                    else None
                ),
            }
        )

    return {
        "parameter": parameter,
        "points": sweep_points,
    }
