"""Exact rational linear-algebra balancer for stoichiometry and ionic charge conservation."""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction
from functools import reduce
from typing import Dict, List

from chemsim.parser import ParsedEquation, ParsedSpecies, parse_equation


class BalanceError(ValueError):
    """Raised when a chemical equation cannot be uniquely balanced with positive integers."""


@dataclass(frozen=True)
class BalancedEquation:
    reactants: List[tuple[int, ParsedSpecies]]
    products: List[tuple[int, ParsedSpecies]]
    reversible: bool
    formatted: str
    atom_balance: Dict[str, int]
    charge_balance: int


def _lcm(a: int, b: int) -> int:
    return abs(a * b) // math.gcd(a, b) if a and b else 0


def _rref_fraction(matrix: List[List[Fraction]]) -> tuple[List[List[Fraction]], List[int]]:
    """Compute exact Reduced Row Echelon Form using Fraction arithmetic."""
    m = len(matrix)
    n = len(matrix[0]) if m else 0
    mat = [row[:] for row in matrix]
    pivots: List[int] = []
    r = 0

    for c in range(n):
        if r >= m:
            break
        pivot_row = None
        for i in range(r, m):
            if mat[i][c] != 0:
                pivot_row = i
                break
        if pivot_row is None:
            continue
        mat[r], mat[pivot_row] = mat[pivot_row], mat[r]
        piv_val = mat[r][c]
        mat[r] = [v / piv_val for v in mat[r]]
        for i in range(m):
            if i != r and mat[i][c] != 0:
                factor = mat[i][c]
                mat[i] = [mat[i][j] - factor * mat[r][j] for j in range(n)]
        pivots.append(c)
        r += 1

    return mat, pivots


def balance_equation(equation_str: str) -> BalancedEquation:
    """
    Balance any chemical reaction equation (including redox and ionic charge equations)
    using exact rational nullspace computation.
    """
    parsed: ParsedEquation = parse_equation(equation_str)
    r_species = [t.species for t in parsed.reactants]
    p_species = [t.species for t in parsed.products]

    # Check for duplicate species on same side or across sides
    all_species = r_species + p_species
    n_r = len(r_species)
    n_total = len(all_species)

    # Collect all elements + charge constraint
    elements = sorted({el for sp in all_species for el in sp.atoms})
    has_charge = any(sp.charge != 0 for sp in all_species)

    # Check each element appears on both sides
    r_els = {el for sp in r_species for el in sp.atoms}
    p_els = {el for sp in p_species for el in sp.atoms}
    if r_els != p_els:
        missing_prod = sorted(r_els - p_els)
        missing_react = sorted(p_els - r_els)
        parts = []
        if missing_prod:
            parts.append(f"elements in reactants missing from products: {', '.join(missing_prod)}")
        if missing_react:
            parts.append(f"elements in products missing from reactants: {', '.join(missing_react)}")
        raise BalanceError("Impossible stoichiometry — " + "; ".join(parts))

    # Build matrix M * x = 0 where reactant entries are +count, product entries are -count
    matrix: List[List[Fraction]] = []
    for el in elements:
        row = []
        for idx, sp in enumerate(all_species):
            val = sp.atoms.get(el, 0)
            row.append(Fraction(val if idx < n_r else -val))
        matrix.append(row)

    if has_charge:
        charge_row = [
            Fraction(sp.charge if idx < n_r else -sp.charge)
            for idx, sp in enumerate(all_species)
        ]
        matrix.append(charge_row)

    rref, pivots = _rref_fraction(matrix)
    free_cols = [c for c in range(n_total) if c not in pivots]

    if len(free_cols) == 0:
        raise BalanceError(
            "No non-trivial stoichiometric balance exists (only zero solution)."
        )

    if len(free_cols) > 1:
        raise BalanceError(
            f"Underdetermined reaction system ({len(free_cols)} independent reactions). "
            "Split into elementary steps or specify independent reaction equations."
        )

    # Compute nullspace basis vector with free_col = 1
    free_c = free_cols[0]
    vec = [Fraction(0) for _ in range(n_total)]
    vec[free_c] = Fraction(1)
    for row_idx, piv_c in enumerate(pivots):
        vec[piv_c] = -rref[row_idx][free_c]

    # Normalize signs so first entry is positive
    if vec[0] < 0:
        vec = [-v for v in vec]

    if any(v <= 0 for v in vec):
        raise BalanceError(
            "Cannot balance with all positive coefficients; check if a species belongs on the opposite side."
        )

    # Clear denominators to smallest positive integers
    denoms = [v.denominator for v in vec]
    lcm_den = reduce(_lcm, denoms, 1)
    int_coeffs = [int(v * lcm_den) for v in vec]
    gcd_all = reduce(math.gcd, int_coeffs)
    int_coeffs = [c // gcd_all for c in int_coeffs]

    r_balanced = [(int_coeffs[i], r_species[i]) for i in range(n_r)]
    p_balanced = [(int_coeffs[n_r + j], p_species[j]) for j in range(len(p_species))]

    # Verify exact atom and charge conservation
    atom_check: Dict[str, int] = {el: 0 for el in elements}
    for coeff, sp in r_balanced:
        for el, cnt in sp.atoms.items():
            atom_check[el] += coeff * cnt
    for coeff, sp in p_balanced:
        for el, cnt in sp.atoms.items():
            atom_check[el] -= coeff * cnt
    if any(v != 0 for v in atom_check.values()):
        raise BalanceError("Internal verification failed: atom imbalance detected.")

    lhs_charge = sum(c * sp.charge for c, sp in r_balanced)
    rhs_charge = sum(c * sp.charge for c, sp in p_balanced)
    if lhs_charge != rhs_charge:
        raise BalanceError("Internal verification failed: charge imbalance detected.")

    arrow = " <=> " if parsed.reversible else " -> "

    def _fmt_term(c: int, sp: ParsedSpecies) -> str:
        prefix = f"{c} " if c > 1 else ""
        return f"{prefix}{sp.canonical}"

    formatted = (
        " + ".join(_fmt_term(c, sp) for c, sp in r_balanced)
        + arrow
        + " + ".join(_fmt_term(c, sp) for c, sp in p_balanced)
    )

    lhs_atoms = {
        el: sum(c * sp.atoms.get(el, 0) for c, sp in r_balanced) for el in elements
    }

    return BalancedEquation(
        reactants=r_balanced,
        products=p_balanced,
        reversible=parsed.reversible,
        formatted=formatted,
        atom_balance=lhs_atoms,
        charge_balance=lhs_charge,
    )
