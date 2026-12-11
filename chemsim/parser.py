"""Universal chemical formula, ion, hydrate, phase, and reaction equation parser."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

from chemsim.elements import ELEMENTS

PHASE_TAGS = {"s", "l", "g", "aq"}

# Common shorthand metal cations written without caret, e.g., Fe3+, Cu2+
SHORTHAND_METAL_CATIONS: Dict[str, Tuple[str, int]] = {
    "Fe2+": ("Fe", 2),
    "Fe3+": ("Fe", 3),
    "Cu2+": ("Cu", 2),
    "Zn2+": ("Zn", 2),
    "Mg2+": ("Mg", 2),
    "Ca2+": ("Ca", 2),
    "Ba2+": ("Ba", 2),
    "Al3+": ("Al", 3),
    "Mn2+": ("Mn", 2),
    "Cr3+": ("Cr", 3),
    "Ni2+": ("Ni", 2),
    "Co2+": ("Co", 2),
    "Pb2+": ("Pb", 2),
    "Sn2+": ("Sn", 2),
    "Sn4+": ("Sn", 4),
    "Hg2+": ("Hg", 2),
    "Pt2+": ("Pt", 2),
    "Au3+": ("Au", 3),
}

ARROW_PATTERN = re.compile(r"\s*(<=>|<->|⇌|⇄|-->|->|=>|→|=)\s*")


class FormulaParseError(ValueError):
    """Raised when a chemical formula or equation cannot be parsed."""


@dataclass(frozen=True)
class ParsedSpecies:
    raw: str
    formula: str
    atoms: Dict[str, int]
    charge: int
    phase: Optional[str]
    molar_mass: float

    @property
    def canonical(self) -> str:
        if self.phase:
            return f"{self.formula}({self.phase})"
        return self.formula


@dataclass(frozen=True)
class EquationTerm:
    coefficient: float
    species: ParsedSpecies


@dataclass(frozen=True)
class ParsedEquation:
    raw: str
    reactants: List[EquationTerm]
    products: List[EquationTerm]
    reversible: bool


def _extract_phase_and_charge(token: str) -> Tuple[str, Optional[str], int]:
    """Strip trailing phase tag (s|l|g|aq) and ionic charge from a species string."""
    s = token.strip()
    if not s:
        raise FormulaParseError("Empty chemical species token")

    phase: Optional[str] = None
    phase_match = re.search(r"\((s|l|g|aq)\)$", s, flags=re.IGNORECASE)
    if phase_match:
        phase = phase_match.group(1).lower()
        s = s[: phase_match.start()].strip()

    # Check if electron
    if s in {"e-", "e^-", "e^(-)", "e"}:
        if s == "e":
            raise FormulaParseError("Ambiguous 'e': use 'e-' or 'e^-' for an electron")
        return "e-", phase or "aq", -1

    # Check shorthand metal cations like Fe3+
    if s in SHORTHAND_METAL_CATIONS:
        sym, chg = SHORTHAND_METAL_CATIONS[s]
        return sym, phase, chg

    charge = 0
    # Case 1: Explicit caret charge: ^2+, ^3-, ^+, ^-, ^+2, ^-2, ^(2+)
    caret_match = re.search(r"\^(?:\(?([+-]?\d*[+-]?)\)?)?$", s)
    if "^" in s:
        idx = s.rfind("^")
        chg_str = s[idx + 1 :].strip("()")
        base = s[:idx].strip()
        charge = _parse_charge_text(chg_str, token)
        return base, phase, charge

    # Case 2: Sign before digit at end: Fe+3, SO4-2
    sign_digit_match = re.search(r"([+-])(\d+)$", s)
    if sign_digit_match:
        sign = 1 if sign_digit_match.group(1) == "+" else -1
        charge = sign * int(sign_digit_match.group(2))
        base = s[: sign_digit_match.start()]
        return base, phase, charge

    # Case 3: Repeated +/- at end: Cu++, SO4--
    rep_match = re.search(r"([+-]{2,})$", s)
    if rep_match:
        chars = rep_match.group(1)
        if len(set(chars)) != 1:
            raise FormulaParseError(f"Invalid charge notation in '{token}'")
        charge = len(chars) if chars[0] == "+" else -len(chars)
        base = s[: rep_match.start()]
        return base, phase, charge

    # Case 4: Single trailing + or -: H+, OH-, MnO4-, NH4+, N3-
    if s.endswith("+") or s.endswith("-"):
        charge = 1 if s.endswith("+") else -1
        base = s[:-1]
        return base, phase, charge

    return s, phase, charge


def _parse_charge_text(chg_str: str, raw: str) -> int:
    if not chg_str:
        raise FormulaParseError(f"Empty charge after '^' in '{raw}'")
    if chg_str == "+":
        return 1
    if chg_str == "-":
        return -1
    m1 = re.fullmatch(r"(\d+)([+-])", chg_str)
    if m1:
        val = int(m1.group(1))
        return val if m1.group(2) == "+" else -val
    m2 = re.fullmatch(r"([+-])(\d+)", chg_str)
    if m2:
        val = int(m2.group(2))
        return val if m2.group(1) == "+" else -val
    raise FormulaParseError(f"Invalid charge '{chg_str}' in '{raw}'")


def _parse_group(expr: str, allow_abstract: bool = False) -> Dict[str, int]:
    """Parse a single chemical formula without hydrates or charge."""
    if not expr:
        raise FormulaParseError("Empty chemical formula segment")

    try:
        return _parse_group_strict(expr)
    except FormulaParseError:
        if allow_abstract and re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", expr):
            return {expr: 1}
        raise


def _parse_group_strict(expr: str) -> Dict[str, int]:
    """Strictly parse a chemical formula against the 118 IUPAC elements."""
    stack: List[Dict[str, int]] = [{}]
    i = 0
    n = len(expr)

    while i < n:
        ch = expr[i]
        if ch in "([{":
            stack.append({})
            i += 1
        elif ch in ")]}":
            if len(stack) == 1:
                raise FormulaParseError(f"Unmatched closing bracket '{ch}' in '{expr}'")
            top = stack.pop()
            i += 1
            num_start = i
            while i < n and expr[i].isdigit():
                i += 1
            mult = int(expr[num_start:i]) if i > num_start else 1
            for el, cnt in top.items():
                stack[-1][el] = stack[-1].get(el, 0) + cnt * mult
        elif ch.isupper():
            j = i + 1
            while j < n and expr[j].islower():
                j += 1
            sym = expr[i:j]
            if sym not in ELEMENTS:
                raise FormulaParseError(f"Unknown chemical element '{sym}' in '{expr}'")
            k = j
            while k < n and expr[k].isdigit():
                k += 1
            cnt = int(expr[j:k]) if k > j else 1
            stack[-1][sym] = stack[-1].get(sym, 0) + cnt
            i = k
        else:
            raise FormulaParseError(f"Unexpected character '{ch}' in formula '{expr}'")

    if len(stack) != 1:
        raise FormulaParseError(f"Unclosed bracket in formula '{expr}'")
    return stack[0]


def parse_species(token: str, allow_abstract: bool = False) -> ParsedSpecies:
    """Parse any species string into element counts, charge, phase, and molar mass."""
    base, phase, charge = _extract_phase_and_charge(token)
    if base == "e-":
        return ParsedSpecies(
            raw=token.strip(),
            formula="e-",
            atoms={},
            charge=-1,
            phase=phase,
            molar_mass=0.00054858,
        )

    # Split hydrates/adducts on middle dot '·', '.', or '*'
    parts = re.split(r"[·.*]", base)
    total_atoms: Dict[str, int] = {}
    for part in parts:
        part = part.strip()
        if not part:
            raise FormulaParseError(f"Empty hydrate/adduct segment in '{token}'")
        m = re.match(r"^(\d+)(.+)$", part)
        if m:
            mult = int(m.group(1))
            sub_formula = m.group(2)
        else:
            mult = 1
            sub_formula = part
        sub_atoms = _parse_group(sub_formula, allow_abstract=allow_abstract)
        for el, cnt in sub_atoms.items():
            total_atoms[el] = total_atoms.get(el, 0) + cnt * mult

    if not total_atoms:
        raise FormulaParseError(f"No elements found in species '{token}'")

    mass = sum(
        (ELEMENTS[el].atomic_mass if el in ELEMENTS else 50.0) * cnt
        for el, cnt in total_atoms.items()
    )
    # Reconstruct clean formula without phase tag
    clean_formula = token.strip()
    if phase:
        clean_formula = re.sub(r"\((s|l|g|aq)\)$", "", clean_formula, flags=re.IGNORECASE).strip()
    if clean_formula in SHORTHAND_METAL_CATIONS:
        sym, chg = SHORTHAND_METAL_CATIONS[clean_formula]
        clean_formula = f"{sym}^{chg}+"

    return ParsedSpecies(
        raw=token.strip(),
        formula=clean_formula,
        atoms=total_atoms,
        charge=charge,
        phase=phase,
        molar_mass=round(mass, 5),
    )


def _split_side_terms(side_str: str, allow_abstract: bool = False) -> List[EquationTerm]:
    """
    Split a reaction side on '+' separators WITHOUT breaking ionic charges like 'Fe^3+ + e-'.
    Separators are '+' surrounded by whitespace, OR '+' following a closing phase/species
    before a new species start.
    """
    s = side_str.strip()
    if not s:
        raise FormulaParseError("Empty side in chemical equation")

    # Normalize spaced '+' vs ionic '+'
    # Tokenize by spaces first, then merge/split cleanly
    # Actually in chemical equations, terms are separated by ' + ' or '+' followed by space or digit/uppercase after a non-caret/non-charge token.
    # Safe heuristic: replace ' + ' with delimiter, and also '+' followed by whitespace, and '+' between ')' and letter/digit.
    delim = " __PLUS__ "
    # First protect explicit charges like ^2+, +3, Fe3+, H+, NH4+, e-
    # Replace whitespace-bounded '+' or '+' followed by space
    protected = re.sub(r"\s+\+\s+", delim, s)
    # Also handle cases like "H2+O2" or "CH4+2O2" where '+' is not at end of ion and not after '^'
    if delim not in protected and "+" in protected:
        # Split on '+' that are followed by uppercase letter or digit+uppercase (not end of string and not after '^')
        protected = re.sub(r"(?<!\^)\+(?=\s*(?:\d+\s*)?[A-Z])", delim, protected)

    raw_terms = [t.strip() for t in protected.split("__PLUS__") if t.strip()]
    terms: List[EquationTerm] = []
    for raw_term in raw_terms:
        m = re.match(r"^(\d+(?:\.\d+)?)\s*(.+)$", raw_term)
        if m:
            coeff = float(m.group(1))
            spec_str = m.group(2).strip()
        else:
            coeff = 1.0
            spec_str = raw_term
        if coeff <= 0:
            raise FormulaParseError(f"Stoichiometric coefficient must be positive in '{raw_term}'")
        species = parse_species(spec_str, allow_abstract=allow_abstract)
        terms.append(EquationTerm(coefficient=coeff, species=species))
    return terms


def parse_equation(equation_str: str, allow_abstract: bool = False) -> ParsedEquation:
    """Parse a full chemical reaction equation (reactants arrow products)."""
    s = equation_str.strip()
    if not s:
        raise FormulaParseError("Empty chemical equation")

    matches = list(ARROW_PATTERN.finditer(s))
    if len(matches) != 1:
        raise FormulaParseError(
            "Equation must contain exactly one reaction arrow (->, <=>, <->, ⇌, =)"
        )
    m = matches[0]
    arrow = m.group(1)
    reversible = arrow in {"<=>", "<->", "⇌", "⇄"}

    lhs = s[: m.start()].strip()
    rhs = s[m.end() :].strip()
    reactants = _split_side_terms(lhs, allow_abstract=allow_abstract)
    products = _split_side_terms(rhs, allow_abstract=allow_abstract)

    return ParsedEquation(
        raw=equation_str,
        reactants=reactants,
        products=products,
        reversible=reversible,
    )
