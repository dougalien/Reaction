"""Solid solutions: minerals whose composition varies between endmembers.

Each one is an ideal mixture on ``sites`` equivalent sites, so the activity of endmember i is x_i^sites
(EQ3/6's type 1).  At equilibrium with the fluid x_i = (Q_i/K_i)^(1/sites), and the solid solution is
stable when these add up to one or more: a phase whose amount is an unknown and whose condition is
sum x_i = 1, solved the same way as the gas phase (see ``equilibrium.py``).

A solid solution may instead mix on two or more kinds of sites (``site_model``, from solid_solution_sites.tsv):
the activity of an endmember is then the product over its sites of the site fractions raised to their
multiplicities, normalised so that the pure endmember has activity one (ideal mixing on each site, as in the
"ideal site mixing" of Holland and Powell's models).  The serpentine with Fe(III) (``table(fe3_serpentine=True)``)
is of this kind.

Ideal mixing ignores the miscibility gaps of real carbonates and feldspars at low temperature, where it
overstates how much of a minor endmember goes in.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

DATA = Path(__file__).with_name("data") / "solid_solutions.tsv"
SITES = Path(__file__).with_name("data") / "solid_solution_sites.tsv"


@dataclass(frozen=True)
class SolidSolution:
    name: str
    sites: float
    endmembers: tuple[str, ...]
    source: str
    # two-kind-of-site mixing: for each endmember, ((site, ((ion, count), ...)), ...); None = ideal on ``sites``
    site_model: tuple | None = None


@lru_cache(maxsize=4)
def table(fe3_serpentine: bool = False) -> tuple[SolidSolution, ...]:
    """The solid solutions; with ``fe3_serpentine`` the serpentine mixes Mg, Fe2+, Fe3+ and vacancies on its
    octahedral sites and Si and Fe3+ on its tetrahedral sites (chrysotile, greenalite, Mg-cronstedtite,
    hisingerite), instead of Mg and Fe2+ on three octahedral sites."""
    rows = list(_one_site())
    if fe3_serpentine:
        rows = [_site_entry(r.name, "fe3") if r.name == "serpentine" else r for r in rows]
    return tuple(rows)


def _site_entry(name: str, variant: str) -> SolidSolution:
    members: dict[str, list] = {}
    for line in SITES.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#") or line.startswith("solid_solution\t"):
            continue
        ss, var, member, site, occ = line.split("\t")
        if ss != name or var != variant:
            continue
        ions = tuple((ion, float(n)) for ion, n in (part.split(":") for part in occ.split(",")))
        members.setdefault(member, []).append((site, ions))
    if not members:
        raise KeyError(f"no site model {variant!r} for {name!r}")
    size = {}
    for member, sites in members.items():
        for site, ions in sites:
            n = sum(c for _, c in ions)
            if size.setdefault(site, n) != n:
                raise ValueError(f"{name}: site {site} holds {n} in {member} but {size[site]} in another endmember")
    return SolidSolution(name, max(size.values()), tuple(members),
                         f"site mixing ({variant}), solid_solution_sites.tsv",
                         tuple((m, tuple(s)) for m, s in members.items()))


@lru_cache(maxsize=1)
def _one_site() -> tuple[SolidSolution, ...]:
    rows = []
    for line in DATA.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#") or line.startswith("name\t"):
            continue
        name, sites, members, source = line.split("\t")
        rows.append(SolidSolution(name, float(sites), tuple(members.split(";")), source))
    return tuple(rows)


def by_name() -> dict[str, SolidSolution]:
    return {s.name: s for s in table()}
