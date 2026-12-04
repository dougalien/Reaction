"""Run a scenario card on the equilibrium engine and package the numbers for the results window.

A run takes a fluid along a straight line in temperature and pressure and, at every point, finds the
equilibrium of the whole closed system: the aqueous species, plus whichever minerals are stable.  The
equilibrium constants are computed from Gibbs energies at each (T, P), so pressure is as free as
temperature: there is no fixed-pressure database anywhere.  In *static* mode minerals stay and can
redissolve.  In *flow-through* mode minerals are left behind as they form and never redissolve, so only
the fluid goes on; the run reports everything left behind so far.  In *flush* mode (Bethke's flush model)
the solids stay and, after each step, fresh starting fluid displaces the fluid (all of it by default), as
around a shell sinking through an ocean of water.
"""
from __future__ import annotations

import dataclasses
import datetime as _dt
import json
import math
import multiprocessing
import os
import re
import threading
import time
import uuid
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
from pathlib import Path
from typing import Callable

import numpy as np

from ..constants import WATER_MOLES_PER_KG
from ..database import load_data0
from ..database.model import Kind
from ..equilibrium import REDOX_APART, System, redox_intermediates
from ..kinetics import (SolidSolutionGrowth, magnetite_deposition, olivine_avrami, MALVOISIN_T_RANGE_C, SeawaterCarbonateLaw, basalt_glass, olivine_serpentinization,
                        rate_law, seawater_rate_law)
from ..network import ORGANIC_LIGANDS, PROTON, WATER, organic_held_apart
from ..path import PathPoint, ReactionPath, Reactant, _composition_row, bulk_over, mineral_reactant
from ..phasesep import phase_state, salinity_from_chloride
from ..solidsolution import table as solid_solution_table
from .. import sorption as sorption_mod
from ..sorption import EdgeSites, LinearSorber, Sorption, exchanger_loading
from ..speciation import PH, Couple, Eh, LogFO2, Molal, Pe, Speciation, speciate
from ..thermo import validity
from ..transport import Column
from ..thermo.eosdb import DEFAULT_MASTERS, load_eos_database
from .. import catabolic, isotopes, marine
from . import analysis, config, rocks
from .fluids import AIR_LOG_FO2, PRESETS, preset
from .names import pretty_mineral, pretty_species
from .scenario import ALWAYS_EXCLUDED, MODE_LABELS, Scenario, depth_m, is_shell, reactant_ssa_m2_g

Progress = Callable[[float, str], None]

TRACE = 1e-12          # mol per kg of water of a component only a reactant brings in
BAND_PERCENTILES = (5.0, 95.0)            # the shaded range: the middle 90% of the uncertainty runs
BAND_SEED = 20261025                      # fixed, so the same card gives the same range
AMOUNT_GROUPS = ("species", "elements", "minerals", "gas", "sorbed")      # a missing key there means none
AXES = {"temperature_c": ("Temperature", "°C"), "pressure_bar": ("Pressure", "bar")}


def alkalinity(db, spec) -> float:
    """Total alkalinity of a speciation, eq per kg of water: each species counts the protons it can take
    up relative to CO2, B(OH)3, H2O and SO4-2 (HCO3- 1, CO3-2 2, B(OH)4- 1, OH- 1, H+ -1, HSO4- -1, ...)."""
    a = 0.0
    for name, st in spec.species.items():
        if name == "HCO3-":
            a += st.molality
        elif name == PROTON:
            a -= st.molality
        else:
            rx = db.species[name].reaction
            if rx:
                a += st.molality * (rx.get("HCO3-", 0.0) - rx.get(PROTON, 0.0))
    return a


def marine_water(db, sc: Scenario, spec) -> tuple[float, float, float] | None:
    """Salinity and total alkalinity and DIC (mol per kg of seawater) of the card's water: the card's own
    values where given, otherwise from the speciation (salinity 1.80655 x chlorinity)."""
    dic_molal = spec.totals.get("HCO3-", 0.0)
    if not dic_molal and sc.dic_umol_kg is None:
        return None
    solutes = sum(st.molality * (db.molecular_weight(n) or 0.0) for n, st in spec.species.items()) / 1000.0
    per_kg_sw = 1.0 / (1.0 + solutes)                    # kg of water per kg of seawater
    s = sc.salinity if sc.salinity is not None else \
        1.80655 * spec.totals.get("Cl-", 0.0) * 35.453 * per_kg_sw
    ta = sc.alkalinity_umol_kg * 1e-6 if sc.alkalinity_umol_kg is not None else alkalinity(db, spec) * per_kg_sw
    dic = sc.dic_umol_kg * 1e-6 if sc.dic_umol_kg is not None else dic_molal * per_kg_sw
    return s, ta, dic


def marine_log_omega(water, mineral: str):
    """log Omega of calcite or aragonite at (t_c, p_bar) in this marine water, or None outside the
    constants' range (the rate law then uses the database's saturation).  ``water`` is (salinity, TA, DIC)
    or a function of the pressure giving them (a water profile)."""
    @lru_cache(maxsize=4096)
    def at(t_c: float, p_bar: float):
        s, ta, dic = water(p_bar) if callable(water) else water
        if not marine.in_range(s, t_c, p_bar):
            return None
        return math.log10(getattr(marine.solve(s, t_c, p_bar, ta, dic), f"omega_{mineral}"))
    # pressure to 1e-6 bar: a buried shell moves 1 cm per 0.001 bar, and the pore water changes over mm
    return lambda t_c, p_bar: at(round(t_c, 4), round(p_bar, 6))


SINKING_KINETIC_TOL = 3e-4      # see _march
BURIAL_KINETIC_TOL = 3e-3       # buried shell: 11.61 ug against the exact 11.46 (1.3%); 3e-4 gives 11.50 at 3x the time


def sinking_speed(ug: float) -> float:
    """Settling speed of a planktonic foram test, m/s, from its mass in µg: Takahashi and Bé (1984),
    w = 10^2.06 W^0.64 m/day (about 500 m/day at 10 µg).  Spines and cytoplasm change it; the measured
    spread is wide (G. glutinata, 3 µg: about 330 m/day; G. menardii, 27 µg: about 1100 m/day)."""
    return 10.0 ** 2.06 * max(ug, 0.01) ** 0.64 / 86400.0


class _Evaporation(Reactant):
    """Water removed so that the concentration factor grows by the same ratio at every step: after
    step xi of ``steps``, 1 - factor^(-xi/steps) kg of the starting kilogram is gone."""

    def __init__(self, name, composition, amount, *, factor: float, steps: int):
        super().__init__(name, composition, amount)
        self.factor, self.steps = factor, steps

    def reacted(self, xi: float) -> float:
        return min(self.amount, max(0.0, 1.0 - self.factor ** (-xi / self.steps)))


# starting isotope values when the card gives none: seawater as measured, the rest typical values to replace
ISOTOPE_FLUIDS = {
    "seawater": {"d18O": 0.0, "dD": 0.0, "d13C": 0.0, "d34S": 21.0, "Sr": 7.8, "87Sr/86Sr": 0.70918},
    "vent_fluid": {"d18O": 1.0, "dD": 1.0, "d13C": -4.0, "d34S": 4.0, "Sr": 7.8, "87Sr/86Sr": 0.7035},
    "formation_brine": {"d18O": 2.0, "dD": -20.0, "d13C": -5.0, "d34S": 20.0, "Sr": 600.0, "87Sr/86Sr": 0.7100},
    "rainwater": {"d18O": -8.0, "dD": -54.0, "d13C": -9.0, "d34S": 5.0, "Sr": 0.002, "87Sr/86Sr": 0.7100},
}
ISOTOPE_ROCKS = {"basalt_glass": {"d18O": 5.7, "dD": -70.0, "d13C": -6.0, "d34S": -0.9, "Sr": 115.0,
                                  "87Sr/86Sr": 0.7027}}



def bdot_range_note(sc: Scenario) -> str | None:
    """A suggestion to use b-gamma when a B-dot card goes above 300 C or 1 kbar, where Helgeson's (1969)
    B-dot table ends (0-300 C along the saturation curve, with no pressure term)."""
    if sc.activity_model != "bdot":
        return None
    t_top = max(sc.t_start_c, sc.t_end_c, sc.mix_t_c if sc.mix_with and sc.mix_t_c is not None else -1e9)
    p_top = max(sc.p_start_bar, sc.p_end_bar)
    if t_top <= 300.0 and p_top <= 1000.0:
        return None
    return ("This path goes above 300 C or 1 kbar. B-dot (Helgeson 1969) is tabulated from 0 to 300 C along the "
            "saturation curve and has no pressure term, so it is held at its 300 C value here. b-gamma "
            "(Helgeson, Kirkham and Flowers 1981) has a b that depends on temperature and pressure, tabulated "
            "to 500 C and 5 kbar; choose it under Activity model on the card.")

KINETIC_MAGNETITE_BLOCKS = ("hematite", "maghemite", "goethite", "lepidocrocite")
# kinetic solid solutions: name, endmembers, sites, the mineral whose Palandri and Kharaka (2004) constants are used
KINETIC_SOLID_SOLUTIONS = (("serpentine", ("chrysotile", "greenalite"), 3.0, "chrysotile"),
                           ("ferroan brucite", ("brucite", "ferrous hydroxide"), 1.0, "brucite"))


class EngineUnavailable(RuntimeError):
    """The thermodynamic data the engine needs could not be found."""



# Net acidity of a mine water, mg/kg as CaCO3 (Kirby and Cravotta 2005, Applied Geochemistry 20, 1920-1940):
# the free acid plus the acid that the dissolved Fe, Al and Mn release when they oxidize and precipitate as
# hydroxides (Fe(II) 2, Fe(III) 3, Al 3, Mn 2 equivalents per mole), less the carbonate and hydroxide alkalinity.
# The H+ in HSO4- is counted too, so the acid of oxidized pyrite (4 H+ per FeS2) is all accounted for.
# Below pH about 4.5 most of the acid of a mine water is in its metals, not in its free H+.
ACIDITY_METALS = {"Al": ("Al+3", None), "Mn": ("Mn+2", None), "Fe": ("Fe+2", "Fe+3")}
MG_CACO3_PER_EQ = 50.04e3


def net_acidity(db, spec) -> float:
    """Net acidity (mg/kg as CaCO3) of a speciated fluid.  Each Fe species counts as Fe(III) by the O2 in its
    formation reaction from Fe+2 (Fe+3, FeOH+2, FeSO4+ ...), else as Fe(II)."""
    eq = 10.0 ** -spec.ph                                   # free acid, from the pH as Kirby and Cravotta do,
    if "HSO4-" in spec.species:                             # and the H+ held as bisulfate, which their formula
        eq += spec.species["HSO4-"].molality                # leaves out (a fifth of the acid near pH 2)
    for name, st in spec.species.items():
        sp = db.species.get(name)
        if sp is None or st.molality <= 0:
            continue
        for el, n in sp.elements.items():
            if el == "Al":
                eq += 3.0 * n * st.molality
            elif el == "Mn":
                eq += 2.0 * n * st.molality
            elif el == "Fe":
                o2 = sp.reaction.get("O2(g)", 0.0) + sp.reaction.get("O2", 0.0)
                ferric = min(max(4.0 * o2 / n, 0.0), 1.0)    # a sulfide complex (O2 < 0) counts as Fe(II)
                eq += (2.0 + ferric) * n * st.molality
    alk = sum(k * spec.species[s].molality for s, k in (("HCO3-", 1.0), ("CO3-2", 2.0), ("OH-", 1.0))
              if s in spec.species)
    return (eq - alk) * MG_CACO3_PER_EQ


def _sig(x: float | None, digits: int = 6):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return None
    return float(f"{x:.{digits}g}")


def _duration_words(seconds: float) -> str:
    """A time in the largest unit that keeps it above one: '3.2 hours', '45 days'."""
    for unit, size in (("years", 3.15576e7), ("days", 86400.0), ("hours", 3600.0), ("minutes", 60.0)):
        if seconds >= size:
            n = float(f"{seconds / size:.3g}")
            return f"{n:,g} {unit[:-1] if n == 1 else unit}"
    return f"{float(f'{seconds:.3g}'):g} seconds"


# common names of minerals that the database lists under another name
MINERAL_ALIASES = {"serpentine": "chrysotile", "lizardite": "chrysotile", "orthoclase": "K-feldspar",
                   "microcline": "K-feldspar", "sanidine": "K-feldspar", "k-spar": "K-feldspar",
                   "kspar": "K-feldspar", "potassium feldspar": "K-feldspar", "alkali feldspar": "K-feldspar",
                   "chlorite": "clinochlore", "apatite": "hydroxyapatite", "sio2(am)": "amorphous silica",
                   "silica gel": "amorphous silica", "opal": "amorphous silica", "plagioclase an100": "anorthite",
                   "plagioclase an0": "albite", "enstatite fs0": "enstatite",
                   # shells and tests of low-magnesium calcite
                   "foram": "calcite", "forams": "calcite", "foraminifera": "calcite", "foram calcite": "calcite",
                   "foraminiferal ooze": "calcite", "coccoliths": "calcite", "chalk": "calcite",
                   # and of aragonite
                   "pteropod": "aragonite", "pteropods": "aragonite", "pteropod aragonite": "aragonite",
                   "pteropod shells": "aragonite"}
# group names that have no single formula: the endmembers to choose from
GROUP_NAMES = {"plagioclase": "albite, anorthite", "pyroxene": "enstatite, ferrosilite, diopside, hedenbergite",
               "clinopyroxene": "diopside, hedenbergite", "orthopyroxene": "enstatite, ferrosilite",
               "augite": "diopside, hedenbergite", "garnet": "grossular, andradite, pyrope, almandine",
               "biotite": "phlogopite, annite", "mica": "muscovite, phlogopite, annite",
               "amphibole": "tremolite", "hornblende": "tremolite",
               "actinolite": "tremolite", "feldspar": "albite, anorthite, K-feldspar"}


class Engine:
    def __init__(self, data_dir: str | Path | None = None):
        self._marine = None
        self.data_dir = Path(data_dir) if data_dir else config.external_dir()
        self._db = None
        self._load_lock = threading.Lock()
        self.run_lock = threading.Lock()
        self._advice: dict[tuple, list[str]] = {}
        self._prepared = None                    # (card, _prepare's result) of the last uncertainty run
        self._pool, self._pool_size = None, 0

    # ---- data -----------------------------------------------------------------------------------
    @property
    def db(self):
        with self._load_lock:
            if self._db is None:
                obigt, eq36 = self.data_dir / "OBIGT", self.data_dir / "EQ36_DB" / "data0.cmp"
                if not (obigt / "inorganic_aq.csv").exists():
                    raise EngineUnavailable(
                        f"Thermodynamic data not found in {self.data_dir}. Expected OBIGT/ with the "
                        f"CHNOSZ csv files; scripts/fetch_references.ps1 downloads them, or set "
                        f"REACTION_DATA_DIR.")
                # ion sizes from an installed EQ3/6 database, else the bundled table of its values
                ion_sizes = load_data0(eq36) if eq36.exists() else "table"
                self._db = load_eos_database(obigt, "current", eq36_database=ion_sizes)
            return self._db

    def status(self) -> dict:
        try:
            db = self.db
        except EngineUnavailable as exc:
            return {"ready": False, "message": str(exc)}
        return {"ready": True, "message": f"{db.title}, {len(db)} species"}

    # ---- how far to trust the thermodynamics along a path ---------------------------------------
    def reliability(self, points: list[tuple[float, float]]) -> list[validity.Reliability]:
        db = self.db
        out = []
        for t, p in points:
            try:
                out.append(validity.water_ionization_check(db, t, p))
            except Exception:                          # outside the liquid field of water
                out.append(validity.Reliability(t, p, float("nan"), float("nan"), "poor"))
        return out

    def advisories(self, sc: Scenario) -> list[str]:
        """Warnings about a card's path that do not stop a run, cached per path."""
        if sc.problems():
            return []
        key = (sc.t_start_c, sc.t_end_c, sc.p_start_bar, sc.p_end_bar, sc.mix_with, sc.mix_ratio, sc.mix_t_c)
        if key not in self._advice:
            if len(self._advice) > 64:
                self._advice.clear()
            pts = [sc.tp(i / 40) for i in range(41)]
            self._advice[key] = reliability_notes(pts, self.reliability(pts), sc.varies)
        model = bdot_range_note(sc)
        return list(getattr(self.db, "data_notes", [])) + self._advice[key] + ([model] if model else [])

    # ---- one run --------------------------------------------------------------------------------
    def run(self, sc: Scenario, progress: Progress | None = None) -> dict:
        problems = sc.problems()
        if problems:
            raise ValueError("; ".join(problems))
        progress = progress or (lambda f, m: None)
        if sc.kinetics and sc.kinetic_magnetite:
            # the other Fe(III) oxides would otherwise take magnetite's place at once
            sc = dataclasses.replace(sc, blocked_minerals=list(sc.blocked_minerals) + [
                m for m in KINETIC_MAGNETITE_BLOCKS if m.lower() not in {b.lower() for b in sc.blocked_minerals}])
        if sc.transport:
            return self._transport(sc, progress)
        started = time.time()
        db = self.db
        fluid = sc.fluid_spec()
        sp0, fluid_notes, added, mix, system, bulk0 = self._prepare(sc, progress)
        points = sc.points()
        modes = ["static", "flow_through"] if sc.mode == "both" else [sc.mode]
        rels = self.reliability(points)

        notes: list[str] = list(fluid_notes)
        runs: dict[str, dict] = {}
        share = 1.0 / (1 + sc.uncertainty_runs)          # of the progress bar, for the main run
        for k, mode in enumerate(modes):
            def tick(i, n, k=k):
                progress(share * (k + i / n) / len(modes), f"{MODE_LABELS[modes[k]]}: {i} of {n} points")
            runs[mode] = self._march(system, bulk0, points, sc, mode, tick, notes, mix, sp0)
        if sc.uncertainty_runs:
            notes.extend(self._uncertainty(sc, modes, runs, lambda f, m: progress(share + (1.0 - share) * f, m)))

        for run in runs.values():
            notes.extend(run.pop("warnings"))
        top = max((v for run in runs.values() for v in run["properties"]["ionic_strength"] if v is not None),
                  default=0.0)
        if sc.activity_model == "pitzer":
            notes.append("Activity coefficients from Pitzer's equations (PHREEQC pitzer.dat parameters); the "
                         "complexes of Na, K, Ca, Mg, Cl, sulfate and carbonate are in those parameters. The "
                         "equilibrium constants of the species and minerals pitzer.dat lists are pitzer.dat's own, "
                         "with its molar volumes for pressure (Appelo and others 2014); the rest are the "
                         "database's (HKF). pitzer.dat is fitted for about 0-200 C and 1-1000 atm.")
        elif top > 1.0:
            label = {"bdot": "B-dot", "bgamma": "b-gamma", "davies": "Davies"}.get(sc.activity_model,
                                                                                   sc.activity_model)
            notes.append(f"Ionic strength reaches {top:.1f} mol/kg. The {label} "
                         f"equation is unreliable above about 1 mol/kg; choose Pitzer on the card for brines.")
        model_note = bdot_range_note(sc)
        if model_note:
            notes.append(model_note)
        for mode, run in runs.items():
            _phase_split(run, points)
            notes.extend(phase_notes(run, points, MODE_LABELS[mode] if len(runs) > 1 else "",
                                     sc.follow_phase))
        if sc.exchange_meq > 0 or sc.hfo_g > 0 or sc.clay_grams():
            notes.append("Sorption uses PHREEQC's constants (phreeqc.dat): Gaines-Thomas exchange, the exchange species "
                         "taking their cation's activity coefficient, and the Dzombak and Morel (1990) diffuse-layer model "
                         "for hydrous ferric oxide (89 g/mol Fe, 600 m2/g, 0.2 weak and 0.005 strong sites per Fe). "
                         "The constants are for 25 °C; exchange constants with an enthalpy follow van 't Hoff, the rest "
                         "are held at their 25 °C values.")
        notes.extend(clay_notes(sc))
        notes.extend(redox_notes(sc))
        if sc.solid_solutions:
            notes.append("Solid solutions mix ideally on their sites (the EQ3/6 models). Real carbonates and "
                         "feldspars unmix at low temperature, so there the minor endmember is overstated.")
        notes = [n for n in notes if not n.startswith("water density")]       # covered by reliability
        notes.extend(reliability_notes(points, rels, sc.varies))
        start_elements: dict[str, float] = {}
        for name, st in sp0.species.items():
            sp = db.species.get(name)
            for el, k in (sp.elements.items() if sp is not None else ()):
                if el not in ("H", "O"):
                    start_elements[el] = start_elements.get(el, 0.0) + k * st.molality
        names = _catalog(db, runs, sc)
        known = {n.lower() for n in db.species}
        blocked_unknown = [b for b in sc.blocked_minerals if b.lower() not in known
                           and b.lower() not in ("dolomite,ordered", "dolomite,disordered")]  # old defaults
        if blocked_unknown:
            notes.append("Not in the database, so ignored: " + ", ".join(blocked_unknown))
        notes.extend(fluid.caveats)
        if sc.mixing:
            notes.extend(c for c in preset(sc.mix_with).caveats if c not in fluid.caveats)
        seen: list[str] = []
        for n in notes:
            if n not in seen:
                seen.append(n)
        progress(1.0, "Done")

        axes = {key: {"key": key, "label": label, "unit": unit,
                      "values": [_sig(pt[0] if key == "temperature_c" else pt[1]) for pt in points]}
                for key, (label, unit) in AXES.items()}
        varies = sc.varies
        if sc.kinetics:
            last = max(len(points) - 1, 1)
            axes["time"] = {"key": "time", "label": "Time", "unit": sc.duration_unit,
                            "values": [_sig(sc.duration * i / last) for i in range(len(points))]}
            sink = next(iter(runs.values())).get("sink_days") if sc.sinking else None
            if sink:
                days = next(iter(sink.values()))
                axes["time"] = {"key": "time", "label": "Time sinking", "unit": "days",
                                "values": [_sig(d) for d in days]}
            if sc.burial:
                axes["time"] = {"key": "time", "label": "Time since burial began", "unit": "kyr",
                                "values": [_sig(sc.burial_kyr * i / last) for i in range(len(points))]}
                axes["burial"] = {"key": "burial", "label": "Depth below the seafloor", "unit": "cm",
                                  "values": [_sig(sc.burial_depth_cm * i / last) for i in range(len(points))]}
                varies = ["burial", "time"] + varies
            else:
                varies = ["time"] + varies
            if sc.depth_axis and not sc.burial:      # a shell sinking: pressure read as depth in seawater
                axes["depth"] = {"key": "depth", "label": "Depth", "unit": "m",
                                 "values": [_sig(depth_m(pt[1])) for pt in points]}
                varies = ["depth"] + varies
        elif sc.reactants:
            extra = self._reaction_axes(sc, added, len(points))
            axes.update(extra)
            varies = list(extra) + varies
        if sc.evaporating:
            last = max(len(points) - 1, 1)
            axes["evaporation"] = {"key": "evaporation", "label": "Concentration factor", "unit": "times",
                                   "values": [_sig(sc.evaporate ** (i / last)) for i in range(len(points))]}
            varies = ["evaporation"] + varies
        if sc.mixing:
            extra = self._mixing_axes(sc, len(points))
            axes.update(extra)
            # steps even in temperature: temperature is the natural axis, the amounts mixed the other choice
            varies = varies + list(extra) if sc.mix_even_in_t else list(extra) + varies
        return {
            "id": _dt.datetime.now().strftime("%Y%m%d-%H%M%S-") + uuid.uuid4().hex[:4],
            "created": _dt.datetime.now().isoformat(timespec="seconds"),
            "scenario": sc.to_dict(),
            "title": sc.display_title,
            "summary": sc.describe(),
            "database": f"{db.title}; ion sizes from the EQ3/6 database",
            "fluid": {"key": fluid.key, "label": fluid.label, "description": fluid.description,
                      "measured_t_c": fluid.measured_t_c, "source": fluid.source,
                      "analysis": [e.line() for e in sc.fluid_analysis().entries], "ph": fluid.ph,
                      "totals_molal": {pretty_species(k, db.species[k].charge if k in db.species else None):
                                       _sig(v) for k, v in sp0.totals.items()}},
            "axes": axes,
            "varies": varies,
            "x": axes[varies[0] if varies else "temperature_c"],
            "reliability": {"levels": [r.level for r in rels],
                            "deviation": [_sig(r.deviation, 3) for r in rels],
                            "density": [_sig(r.density, 4) for r in rels]},
            "start_elements": {k: _sig(v) for k, v in start_elements.items()},
            "catalog": names,
            "modes": runs,
            "notes": seen,
            "elapsed_s": round(time.time() - started, 1),
        }

    def _transport(self, sc: Scenario, progress: Progress) -> dict:
        """A column run (see transport.py): the fluid at the outlet against pore volumes, and every cell at the
        end against distance, each as one 'mode' with its own axes."""
        started = time.time()
        db = self.db
        fluid = sc.fluid_spec()
        sp0, fluid_notes, added, inflow, system, bulk0 = self._prepare(sc, progress)
        inflow = inflow or sp0
        notes: list[str] = list(fluid_notes)
        self._marine = None                      # the marine carbonate system is for paths only, for now
        if sc.isotopes:
            notes.append("Isotopes are not tracked in a column yet; this run leaves them out.")
        cells = sc.cell_points()
        n = len(cells)
        # the rock in each cell, per kg of pore water, brought to equilibrium with the pore fluid first;
        # minerals with a measured rate stay apart and react at it as the fluid flows
        fill, amounts, kinetic = dict(bulk0), {}, []
        for r in self._reactants(system, sc, added, 2, notes, column=True):
            if r.kinetic:
                kinetic.append(r)
                continue
            for comp, c in r.composition.items():
                fill[comp] = fill.get(comp, 0.0) + c * r.amount
            if r.mineral and db.species[r.mineral].kind == Kind.MINERAL:
                amounts[r.mineral] = amounts.get(r.mineral, 0.0) + r.amount
        entering = {k: v for k, v in inflow.component_totals.items() if k in system.basis}
        for b in system.basis:
            entering.setdefault(b, TRACE)
        blocked = {b.lower() for b in sc.blocked_minerals} | {b.lower() for b in ALWAYS_EXCLUDED}
        shifts = sc.shifts
        dt = sc.duration_s / shifts if kinetic else 0.0          # seconds per shift
        column = Column(system, cells, fill, entering, dispersion=sc.mixing_fraction, minerals=list(amounts),
                        amounts=amounts, suppress=blocked, guess=sp0, kinetic=kinetic, dt=dt)
        progress(0.0, f"Filling {n} cells")
        res = column.run(shifts, snapshots=(0,), progress=lambda s, total: progress(s / total, f"Shift {s} of {total}"))

        def rows(states, where, kin):
            out = []
            for st, (t, p), (left, rates) in zip(states, where, kin or [({}, {})] * len(states)):
                reacted = {r.name: r.amount - left.get(r.name, r.amount) for r in kinetic}
                out.append(None if st is None else self._record(db, PathPoint(0.0, t, p, st, reacted, rates=rates),
                                                                  kinetic))
            return out
        outlet_at = [cells[-1]] * len(res.outlet)
        outlet = _pack(rows(res.outlet, outlet_at, res.outlet_kinetic))
        profile = _pack(rows(res.profile, cells, res.profile_kinetic))
        start = _pack(rows(res.snapshots[0], cells, res.snapshot_kinetic.get(0)))
        for run in (outlet, profile, start):
            add_partition(run, sc)
        rel_cells = self.reliability(cells)
        dx = sc.column_m / n
        pv_axis = {"key": "pore_volumes", "label": "Pore volumes", "unit": "of the column",
                   "values": [_sig(v) for v in res.pore_volumes]}
        dist_axis = {"key": "distance", "label": "Distance from the inlet", "unit": "m",
                     "values": [_sig((i + 0.5) * dx) for i in range(n)]}
        prof_axes = {"distance": dist_axis}
        for key, (label, unit) in AXES.items():
            vals = [pt[0] if key == "temperature_c" else pt[1] for pt in cells]
            if max(vals) - min(vals) > 1e-9:
                prof_axes[key] = {"key": key, "label": label, "unit": unit, "values": [_sig(v) for v in vals]}
        out_axes = {"pore_volumes": pv_axis}
        if kinetic:
            per_pv = sc.duration / sc.pore_volumes                 # in the card's time unit
            out_axes["time"] = {"key": "time", "label": "Time", "unit": sc.duration_unit,
                                "values": [_sig(v * per_pv) for v in res.pore_volumes]}
        outlet.update(axes=out_axes, varies=list(out_axes),
                      reliability={"levels": [rel_cells[-1].level] * len(res.outlet)})
        for run in (start, profile):
            run.update(axes=prof_axes, varies=list(prof_axes), reliability={"levels": [r.level for r in rel_cells]})
        runs = {"outlet": outlet, "start": start, "profile": profile}
        for name, run, where in (("outlet", outlet, outlet_at), ("start", start, cells), ("profile", profile, cells)):
            notes.extend(run.pop("warnings"))
            _phase_split(run, where)
            if name != "start":
                notes.extend(phase_notes(run, where, "the outlet" if name == "outlet" else "the column"))

        k_mix = math.ceil(3.0 * sc.mixing_fraction - 1e-12) if sc.mixing_fraction > 0 else 0
        notes.append(f"Transport as in PHREEQC's TRANSPORT: {n} cells of {dx:.3g} m; each of the {shifts} shifts "
                     f"moves the pore water one cell on, and the dispersivity ({sc.dispersivity_m:g} m) mixes "
                     f"neighbouring cells by {sc.mixing_fraction:.3g} of the difference per shift"
                     + (f" (in {k_mix} mixes, half before and half after the shift)" if k_mix > 1 else "")
                     + ". Minerals, gas and sorbed matter stay in their cell; every cell returns to equilibrium "
                     "at its own temperature and pressure after each move"
                     + (", except for the minerals that react at measured rates." if kinetic else
                        ". Kinetics is not used: the column is at local equilibrium."))
        if kinetic:
            names = " and ".join(", ".join(pretty_mineral(r.mineral) if r.mineral else r.name
                                           for r in kinetic).rsplit(", ", 1))
            sources = "; ".join(dict.fromkeys(r.rate_law.source.split(",")[0] for r in kinetic))
            residence = sc.duration_s / sc.pore_volumes
            velocity = float(f"{sc.column_m / residence * 3.15576e7:.3g}")
            notes.append(f"Kinetics: {names} react{'s' if len(kinetic) == 1 else ''} at measured rates in every cell "
                         f"({sources}), dissolving while the pore fluid is undersaturated"
                         + (" and growing on what is left while it is supersaturated" if any(r.mineral for r in kinetic)
                            else "") +
                         f". The flow lasts {sc.duration:g} {sc.duration_unit}, so the fluid spends "
                         f"{_duration_words(residence)} in the column ({velocity:,g} m per year) and each cell reacts "
                         f"for {_duration_words(dt)} per shift. The surface ({sc.surface_area_cm2_per_g:g} cm2 per g "
                         f"at the start) shrinks as the grains dissolve.")
        if sc.reactants and len(kinetic) < len(sc.reactants):
            notes.append("The reactants were put into every cell and brought to equilibrium with the pore fluid "
                         "before the flow started (a rock such as basalt glass is replaced by what it alters to)."
                         if not kinetic else
                         "The reactants without a measured rate were put into every cell and brought to equilibrium "
                         "with the pore fluid before the flow started.")
        elif kinetic:
            notes.append("The reactants sit in every cell from the start, per kg of pore water; the pore fluid "
                         "reaches them only at their rates.")
        if res.failures:
            first = res.failures[0]
            notes.append(f"No equilibrium was found {len(res.failures)} times (first in cell {first[1] + 1} at "
                         f"shift {first[0]}: {first[2]}); those cells kept their last state, with their matter "
                         f"still counted.")
        if sc.exchange_meq > 0 or sc.hfo_g > 0 or sc.clay_grams():
            notes.append("Sorption uses PHREEQC's constants (phreeqc.dat): Gaines-Thomas exchange and the Dzombak "
                         "and Morel (1990) diffuse-layer model for hydrous ferric oxide; the exchanger and the "
                         "surface start in equilibrium with the pore fluid.")
        notes.extend(clay_notes(sc))
        notes = [x for x in notes if not x.startswith("water density")]
        notes.extend(reliability_notes(cells, rel_cells, sc.varies))
        notes.extend(fluid.caveats)
        seen: list[str] = []
        for x in notes:
            if x not in seen:
                seen.append(x)
        progress(1.0, "Done")
        axes = {"pore_volumes": pv_axis, **prof_axes}
        start_elements: dict[str, float] = {}
        for name, st in inflow.species.items():
            sp = db.species.get(name)
            for el, k in (sp.elements.items() if sp is not None else ()):
                if el not in ("H", "O"):
                    start_elements[el] = start_elements.get(el, 0.0) + k * st.molality
        return {
            "id": _dt.datetime.now().strftime("%Y%m%d-%H%M%S-") + uuid.uuid4().hex[:4],
            "created": _dt.datetime.now().isoformat(timespec="seconds"),
            "scenario": sc.to_dict(),
            "title": sc.display_title,
            "summary": sc.describe(),
            "database": f"{db.title}; ion sizes from the EQ3/6 database",
            "fluid": {"key": fluid.key, "label": fluid.label, "description": fluid.description,
                      "measured_t_c": fluid.measured_t_c, "source": fluid.source,
                      "analysis": [e.line() for e in sc.fluid_analysis().entries], "ph": fluid.ph,
                      "totals_molal": {pretty_species(k, db.species[k].charge if k in db.species else None):
                                       _sig(v) for k, v in inflow.totals.items()}},
            "transport": {"cells": n, "shifts": shifts, "column_m": sc.column_m, "dx_m": dx,
                          "temperatures": [_sig(t) for t, _ in cells], "pressures": [_sig(p) for _, p in cells],
                          "pore_fluid": sc.pore_fluid or sc.fluid, "failures": len(res.failures)},
            "axes": axes,
            "varies": ["pore_volumes"],
            "x": pv_axis,
            "reliability": outlet["reliability"],
            "start_elements": {k: _sig(v) for k, v in start_elements.items()},
            "catalog": _catalog(db, runs, sc),
            "modes": runs,
            "notes": seen,
            "elapsed_s": round(time.time() - started, 1),
        }

    def _prepare(self, sc: Scenario, progress: Progress):
        """The starting fluid, the reactants' names, the second fluid, the system and its bulk."""
        db = self.db
        progress(0.0, f"Speciating {sc.fluid_spec().label.lower()}")
        # with redox held apart the species in between (thiosulfate, organic acids ...) are left out from the
        # start, so that every redox species is counted in its own column
        ligands = [e.species for e in sc.fluid_analysis().entries if e.species in ORGANIC_LIGANDS]
        inter = redox_intermediates(db, list(REDOX_APART) + ligands) if sc.redox_apart else []
        sulfate_only = sc.sulfate_apart and not sc.redox_apart
        if sulfate_only:
            # only the sulfur species in between sulfide and sulfate (thiosulfate, polysulfides, pyrite ...)
            inter = [s for s in redox_intermediates(db, ["H2S"]) if "SO4-2" in db.species[s].reaction]
        sp0, fluid_notes = self.starting_fluid(sc, inter)
        inflow = None
        if sc.transport and sc.pore_fluid and sc.pore_fluid != sc.fluid:
            # a column first filled with another fluid: that one is the start, the card's fluid flows in
            inflow = sp0
            sp0, pore_notes = self.starting_fluid(Scenario(fluid=sc.pore_fluid, activity_model=sc.activity_model,
                                                           methane_sulfate=sc.methane_sulfate))
            fluid_notes = fluid_notes + [f"Pore fluid: {n}" for n in pore_notes]
        basis = [b for b in sp0.basis_names if b not in (WATER, PROTON)]
        added = self._reactant_names(sc)
        for name in added.values():                      # components the fluid does not carry yet
            elements = (rocks.elements_per_gram(rocks.get(name[5:]))[0] if name.startswith("rock:")
                        else db.species[name].elements)
            for el in elements:
                if name.startswith("rock:") and (el == "Fe3" or DEFAULT_MASTERS.get(el) is None):
                    continue                             # ferric iron goes with Fe; Ti is left out
                master = DEFAULT_MASTERS.get(el)
                if el in ("H", "O"):
                    continue
                if master is None:
                    raise ValueError(f"{name} contains {el}, which this calculator cannot track yet")
                if master not in basis:
                    basis.append(master)
            if (sc.hold_methane_apart and name in ("CH4(g)", "CH4") and "CH4" not in basis
                    and "O2(g)" in basis):
                basis.append("CH4")                      # methane added to a fluid without any
        mix = None
        if sc.mixing:
            progress(0.0, f"Speciating {preset(sc.mix_with).label.lower()}")
            mix, mix_notes = self.starting_fluid(Scenario(fluid=sc.mix_with, activity_model=sc.activity_model), inter)
            fluid_notes += [f"Second fluid: {n}" for n in mix_notes]
            basis += [b for b in mix.basis_names if b not in basis and b not in (WATER, PROTON)]
        if inflow is not None:
            mix = inflow
            basis += [b for b in inflow.basis_names if b not in basis and b not in (WATER, PROTON)]
        hold = [b for b in basis if db.species[b].kind != Kind.BASIS]     # CH4, held apart
        if sc.redox_apart:
            if "O2(g)" not in basis:
                raise ValueError("holding redox apart needs fluids whose redox state is tracked (dissolved O2 or "
                                 "H2, air, log fO2, Eh or pe)")
            hold += [h for h, partner in REDOX_APART.items() if h not in hold and (partner is None or partner in basis)]
        elif sulfate_only:
            if "O2(g)" not in basis or "SO4-2" not in basis:
                raise ValueError("holding sulfate apart needs a fluid with sulfate whose redox state is tracked "
                                 "(dissolved O2 or H2, air, log fO2, Eh or pe)")
            if "H2S" not in hold:
                hold.append("H2S")
        blocked = {b.lower() for b in sc.blocked_minerals}
        mixes = [ss for ss in solid_solution_table(fe3_serpentine=sc.serpentine_fe3) if ss.name not in blocked] \
            if sc.solid_solutions and sc.minerals_form else []
        sorb = sorption_for(sc)
        system = System(db, [b for b in basis if b not in hold], activity_model=sc.activity_model,
                        gas_phase=sc.gas_phase, hold_apart=hold, solid_solutions=mixes,
                        sorption=sorb if sorb.active else None,
                        suppress=list(inter) + organic_held_apart(db, hold))
        apart = sc.redox_apart or sulfate_only
        bulk0 = bulk_over(system, sp0) if apart else dict(sp0.component_totals)
        for b in basis:
            bulk0.setdefault(b, TRACE)                   # a trace, so the solution has a start
        if apart:                               # each held column too, and O2 in a reduced fluid
            bulk0 = {k: v if k in (WATER, PROTON) else max(v, TRACE) for k, v in bulk0.items()}
        t0 = sp0.temperature_c
        if sorb.exchange_eq > 0 or sorb.edges:
            model = system.model(t0, sp0.pressure_bar)
            have = dict(zip(sp0.basis_names, sp0.ln_activities))
            u = np.array([have.get(b, -50.0) for b in model.names])
        if sorb.exchange_eq > 0:
            # the exchanger starts loaded with the fluid's cations in equilibrium with it (the fluid unchanged)
            gam = {n: st.log_activity * math.log(10.0) - math.log(st.molality)
                   for n, st in sp0.species.items() if st.molality > 0}
            for comp, moles in exchanger_loading(model, u, sorb.exchange_eq, t0, gam).items():
                bulk0[comp] = bulk0.get(comp, 0.0) + moles
        if sorb.edges:
            # so do the clays' edge sites: protonated, deprotonated and holding metals as that fluid sets them
            for comp, moles in EdgeSites(model, sorb.edges, t0).loading(u).items():
                bulk0[comp] = bulk0.get(comp, 0.0) + moles
        if sorb.kd_solid_kg > 0 and sorb.kd:
            # so does the solid with partition coefficients: Kd M times each dissolved species of its metals
            model = system.model(sp0.temperature_c, sp0.pressure_bar)
            held = LinearSorber(model, sorb.kd, sorb.kd_solid_kg).loading(
                {n: st.molality for n, st in sp0.species.items()})
            for comp, moles in held.items():
                bulk0[comp] = bulk0.get(comp, 0.0) + moles
        return sp0, fluid_notes, added, mix, system, bulk0

    def _reactant_names(self, sc: Scenario) -> dict[str, str]:
        """The database name of each reactant on the card (matched without regard to case)."""
        db = self.db
        lower: dict[str, list[str]] = {}
        for name, sp in db.species.items():
            lower.setdefault(name.lower(), []).append(name)
        out = {}
        for r in sc.reactants:
            name = r["name"]
            gas_word = re.fullmatch(r"(.+?)\s+gas|(.+?)\s*\(g\)|(methane|carbon dioxide)", name.strip(), re.I)
            if gas_word:
                stem = (gas_word.group(1) or gas_word.group(2) or gas_word.group(3)).strip()
                stem = {"methane": "CH4", "carbon dioxide": "CO2", "hydrogen": "H2", "nitrogen": "N2",
                        "hydrogen sulfide": "H2S", "oxygen": "O2"}.get(stem.lower(), stem)
                if f"{stem}(g)" in db.species:
                    name = f"{stem}(g)"
            alias = MINERAL_ALIASES.get(name.strip().lower())
            if alias and alias in db.species:
                name = alias
            if name.strip().lower() in GROUP_NAMES and not rocks.find(name):
                members = GROUP_NAMES[name.strip().lower()]
                raise ValueError(f"{name} is a mineral group; react one of its endmembers ({members}), or olivine with "
                                 f"its forsterite content, such as olivine Fo88")
            if name not in db.species:
                hits = lower.get(name.lower(), [])
                minerals = [h for h in hits if db.species[h].kind == Kind.MINERAL]
                rock = rocks.find(name)
                if not hits and rock is not None:
                    if r["unit"] != "g":
                        raise ValueError(f"give {rock.label.lower()} in grams")
                    out[r["name"]] = f"rock:{rock.key}"
                    continue
                if not hits:
                    raise ValueError(f"'{name}' is not a mineral, rock or species in the database")
                name = (minerals or hits)[0]
            if db.species[name].kind not in (Kind.MINERAL, Kind.AQUEOUS, Kind.BASIS, Kind.GAS):
                raise ValueError(f"{name} cannot be a reactant (only minerals, gases and dissolved species)")
            out[r["name"]] = name
        return out

    def _reactants(self, system: System, sc: Scenario, names: dict[str, str], steps: int,
                   notes: list[str] | None = None, column: bool = False) -> list:
        """Each reactant added at a steady rate, all of it by the last step (reaction progress counts
        the steps).  With kinetics, reaction progress is time in seconds: a mineral or glass with a
        measured rate reacts at that rate, anything else is added steadily over the run."""
        out = []
        span = sc.duration_s if sc.kinetics else max(steps - 1, 1)
        area = sc.surface_area_cm2_per_g * 1e-4          # m2 per g
        steady: list[str] = []
        for r in sc.reactants:
            name = names[r["name"]]
            if name.startswith("rock:"):                 # dissolves congruently, never precipitates
                rock = rocks.get(name[5:])
                comp, rock_notes = rocks.components_per_gram(rock, self.db, system.basis)
                if notes is not None:
                    notes.extend(n for n in rock_notes if n not in notes)
                law = None
                if sc.kinetics and rock.key == "basalt_glass":
                    law = basalt_glass(rocks.elements_per_gram(rock)[0]["Si"])
                elif sc.kinetics and rock.key.startswith("olivine_fo"):
                    x_fo = float(rock.key[len("olivine_fo"):]) / 100.0
                    if sc.olivine_avrami:
                        radius_um = 3.0 / (3.3 * sc.surface_area_cm2_per_g) * 1e4
                        law = olivine_avrami(x_fo, radius_um)
                        if notes is not None:
                            notes.append(f"{rock.label}: {law.source}; grain radius {radius_um:.0f} um.")
                    else:
                        law = olivine_serpentinization(x_fo, rocks.elements_per_gram(rock)[0]["Si"])
                    if notes is not None:
                        t_lo, t_hi = MALVOISIN_T_RANGE_C
                        temps = [t for t, _p in sc.points()]
                        note = (f"{rock.label}: rate law {law.source}; reactive surface "
                                f"{sc.surface_area_cm2_per_g:g} cm2 per g, read as geometric surface (smooth "
                                f"44 um grains have about 400 cm2 per g).")
                        if min(temps) < t_lo or max(temps) > t_hi:
                            note += (f" This run goes outside {t_lo:g}-{t_hi:g} C, where the rate is "
                                     f"extrapolated.")
                        notes.append(note)
                elif sc.kinetics:
                    steady.append(rock.label)
                out.append(Reactant(rock.label, comp, r["amount"], (r["amount"] / span, 0.0, 0.0),
                                    rate_law=law, area=area * r["amount"]))
                continue
            if name not in system.net.phase_names and name not in system.net.dep_names:
                raise ValueError(f"{name} cannot be added: its formula needs the redox state of the "
                                 f"fluid, which is not tracked; set the redox state on the card")
            mw = self.db.molecular_weight(name)
            moles = r["amount"] / mw if r["unit"] == "g" else r["amount"]
            law = None
            if sc.kinetics and self.db.species[name].kind == Kind.MINERAL:
                law = (sc.seawater_rates and seawater_rate_law(name, sc.carbonate_rates == "seawater_dong",
                                                           lab=sc.carbonate_rates == "seawater_lab")) \
                    or rate_law(name)
                ssa0 = reactant_ssa_m2_g(r, shells=sc.seawater_rates) or sc.surface_area_cm2_per_g * 1e-4
                if isinstance(law, SeawaterCarbonateLaw) and sc.burial and sc.sediment_column:
                    # the sediment's law, k (1 - Omega)^n per mole: per m2 of this reactant's surface
                    law = SeawaterCarbonateLaw(
                        regimes=((math.log10(sc.sediment().k_per_s() / (ssa0 * mw)), sc.sediment_n, 1.0),),
                        e_kj=0.0, source=f"the sediment's, {sc.sediment_k_pct_day:g}% per day x (1 - Omega)^"
                                         f"{sc.sediment_n:g} (Hales and Emerson 1997, GCA 61, 501, Eqn. 4)")
                if isinstance(law, SeawaterCarbonateLaw) and getattr(self, "_column", None) is not None:
                    z, log_omega = self._column_omega(sc, name)
                    law = dataclasses.replace(law, mineral=name, omega=(
                        lambda t_c, p_bar, z=z, w=log_omega: float(np.interp(sc.burial_cm(p_bar), z, w))))
                elif isinstance(law, SeawaterCarbonateLaw) and self._marine is not None:
                    law = dataclasses.replace(law, omega=marine_log_omega(self._marine, name), mineral=name)
            ssa = reactant_ssa_m2_g(r, shells=sc.seawater_rates)
            shell = law is not None and is_shell(r) and sc.seawater_rates and not (sc.burial and sc.sediment_column)
            if law is not None and notes is not None and (ssa or isinstance(law, SeawaterCarbonateLaw)):
                label = r["name"] if r["name"].lower() == name.lower() else f"{r['name']} ({pretty_mineral(name)})"
                note = (f"{label[0].upper()}{label[1:]}: reactive surface "
                        + (f"{ssa:g} m2 per g (BET, about {ssa * 1e4 / max(sc.surface_area_cm2_per_g, 1e-9):,.0f} "
                           f"times the card's {sc.surface_area_cm2_per_g:g} cm2 per g)" if ssa else
                           f"{sc.surface_area_cm2_per_g:g} cm2 per g")
                        + (f" at the start, the surface per gram rising as the shell dissolves (its pores widen and its walls thin: the "
                           f"whole surface goes as (mass left / mass)^{sc.shell_area_exponent:.3g})"
                           if shell else "")
                        + f"; rate law {law.source}.")
                notes.append(note)
            if sc.kinetics and law is None:
                steady.append(pretty_mineral(name) if self.db.species[name].kind == Kind.MINERAL else name)
            speed = None
            if sc.sinking and law is not None:           # progress is depth: the rate per metre fallen
                speed = (lambda done, moles=moles, mw=mw: sinking_speed((moles - done) * mw * 1e6))
            out.append(mineral_reactant(system, name, moles, rates=(moles / span, 0.0, 0.0),
                                        rate_law=law, area=(ssa if ssa else area) * moles * mw,
                                        area_exponent=(1.0 if sc.burial and sc.sediment_column and law is not None
                                                       else sc.shell_area_exponent if shell else 2.0 / 3.0),
                                        speed=speed))
        if sc.kinetics and sc.kinetic_magnetite:
            law = magnetite_deposition(sc.magnetite_e_kj, sc.magnetite_sigma_mj)
            mw = self.db.molecular_weight("magnetite")
            seed = sc.magnetite_seed_g / mw
            area = 6.0 / (5.2e6 * sc.magnetite_seed_um * 1e-6) * sc.magnetite_seed_g   # m2: spheres, 5.2 g/cm3
            mag = mineral_reactant(system, "magnetite", seed, rates=(0.0, 0.0, 0.0), rate_law=law, area=area)
            mag.product = True
            if sc.magnetite_sigma_mj > 0:            # the seed as spheres of its size, nuclei added to them
                mag.molar_volume = law.molar_volume
                mag.particles = seed * law.molar_volume / (math.pi / 6.0 * (sc.magnetite_seed_um * 1e-6) ** 3)
            out.append(mag)
            if notes is not None:
                temps = [t for t, _p in sc.points()]
                notes.append(f"Kinetic magnetite: {', '.join(KINETIC_MAGNETITE_BLOCKS)} kept from forming (no rates "
                             f"for them; otherwise they form at once in magnetite's place). "
                             f"Magnetite grows from a seed of {sc.magnetite_seed_g:g} g ({sc.magnetite_seed_um:g} um "
                             f"spheres, {area:.3g} m2) at a deposition rate, {law.source}; activation energy "
                             f"{sc.magnetite_e_kj:g} kJ/mol" + (" (none measured: kp held constant)" if not sc.magnetite_e_kj else "")
                             + (f"; nucleation on the other kinetic minerals after Steefel and Van Cappellen (1990, "
                                f"Appendix II; a 3 A, K_ad 100, G_a 71 kJ/mol, their simulation values) with an "
                                f"interfacial energy of {sc.magnetite_sigma_mj:g} mJ/m2 (given on the card; no "
                                f"measured value for magnetite)" if sc.magnetite_sigma_mj > 0 else "; no nucleation")
                             + ("" if max(abs(t - 297.0) for t in temps) <= 25.0 else
                                f"; this run is more than 25 C from the 297 C of the measurement") + ".")
        if sc.kinetics and sc.kinetic_serpentine:
            for ss_name, members, sites, pk in KINETIC_SOLID_SOLUTIONS:
                law0 = rate_law(pk)
                for m in members:
                    if m not in system.net.phase_names:
                        continue
                    g = SolidSolutionGrowth(m, members, sites, law0)
                    rx = mineral_reactant(system, m, 1e-12, rates=(0.0, 0.0, 0.0), rate_law=g, area=0.0)
                    rx.product = True
                    out.append(rx)
                if notes is not None:
                    notes.append(f"{ss_name.capitalize()} ({', '.join(members)}) grows at a rate on the surface of the "
                                 f"minerals reacting (Lichtner 2015 kinetic solid solution, ideal on {sites:g} sites), "
                                 f"with the {pk} constants of Palandri and Kharaka (2004) run as growth: a legacy "
                                 f"assumption (they were measured for dissolution). It does not dissolve again.")
        if steady and notes is not None:
            notes.append(f"No measured rate for {', '.join(steady)}: "
                         + ("brought to equilibrium in every cell instead." if column
                            else "added steadily over the run instead."))
        return out

    def _mixing_axes(self, sc: Scenario, steps: int) -> dict:
        """Second fluid added (kg of its water per kg of the first's) and its fraction of the mixture."""
        kg = [sc.mix_ratio * f for f in sc.fractions()]
        other = preset(sc.mix_with).label.lower()
        return {"mixed": {"key": "mixed", "label": f"{other.capitalize()} added", "unit": "kg per kg",
                          "values": [_sig(k) for k in kg]},
                "mix_fraction": {"key": "mix_fraction", "label": f"Fraction of {other}", "unit": "by mass",
                                 "values": [_sig(k / (1.0 + k)) for k in kg]}}

    def _reaction_axes(self, sc: Scenario, names: dict[str, str], steps: int) -> dict:
        """Reactant added (g per kg of starting water) and the water/rock mass ratio at each step; for
        reactants given only in moles (a titration), the millimoles added."""
        if all(r["unit"] == "mol" for r in sc.reactants):
            mmol = sum(r["amount"] for r in sc.reactants) * 1000.0
            return {"reacted": {"key": "reacted", "label": "Reactant added", "unit": "mmol per kg water",
                                "values": [_sig(mmol * i / max(steps - 1, 1)) for i in range(steps)]}}
        grams = [0.0] * steps
        for r in sc.reactants:
            g = r["amount"] if r["unit"] == "g" else r["amount"] * self.db.molecular_weight(names[r["name"]])
            for i in range(steps):
                grams[i] += g * i / max(steps - 1, 1)
        return {"reacted": {"key": "reacted", "label": "Reactant added", "unit": "g per kg water",
                            "values": [_sig(g) for g in grams]},
                "water_rock": {"key": "water_rock", "label": "Water/rock", "unit": "by mass",
                               "values": [_sig(1000.0 / g) if g > 0 else None for g in grams]}}

    def starting_fluid(self, sc: Scenario, suppress=()) -> tuple[Speciation, list[str]]:
        """Speciate the card's fluid at its measurement temperature, closing the charge balance as the
        card asks.  Returns the speciation and sentences about what was adjusted.  ``suppress`` leaves
        species out (the redox intermediates, when the card holds redox apart)."""
        db = self.db
        fluid = sc.fluid_spec()
        read = analysis.parse(fluid.analysis, fluid.units)
        if read.problems:
            raise ValueError("; ".join(read.problems))
        molal, _ = analysis.molalities(read.entries)
        # organic carbon only as the organic acids the analysis gives, each held apart from carbonate
        suppress = list(suppress) + organic_held_apart(db, [n for n in molal if n in ORGANIC_LIGANDS])
        kind, arg = sc.redox_setting()
        # every redox species counts toward the element total of its basis partner; H2 and O2 carry
        # only the redox state.  The couple (if any) first gives the oxygen fugacity on its own.
        apart = sc.hold_methane_apart
        folded: dict[str, float] = {}
        for name, m in molal.items():
            target = analysis.REDOX.get(name, name) if name in analysis.REDOX else name
            if name == "CH4" and apart:
                target = "CH4"                           # its own component: it never meets sulfate
            if target is not None:
                folded[target] = folded.get(target, 0.0) + m
        if apart and kind != "none" and "HCO3-" in folded and "CH4" not in folded and "CH4" in db.species:
            folded["CH4"] = TRACE                        # a column of its own, so a run can add some
        constraints = {name: Molal(m) for name, m in folded.items()}
        constraints[PROTON] = PH(fluid.ph)
        redox = {"air": lambda: LogFO2(AIR_LOG_FO2), "log_fo2": lambda: LogFO2(arg),
                 "eh": lambda: Eh(arg), "pe": lambda: Pe(arg)}.get(kind, lambda: None)()

        def solve(balance_on=None):
            if kind != "couple":
                return speciate(db, fluid.measured_t_c, constraints, redox=redox, suppress=suppress,
                                pressure_bar=fluid.measured_p_bar, balance_on=balance_on, activity_model=sc.activity_model)
            own = dict(constraints)
            partner = analysis.REDOX[arg]
            if partner is not None:
                rest = folded[partner] - (0.0 if arg == "CH4" and apart else molal[arg])
                own[partner] = Molal(rest)
            own[arg] = Molal(molal[arg])
            first = speciate(db, fluid.measured_t_c, own, redox=Couple(arg), suppress=suppress,
                             pressure_bar=fluid.measured_p_bar, balance_on=balance_on, activity_model=sc.activity_model)
            return speciate(db, fluid.measured_t_c, constraints, redox=LogFO2(first.log_fo2), suppress=suppress,
                            pressure_bar=fluid.measured_p_bar, balance_on=balance_on, activity_model=sc.activity_model)
        notes = list(read.notes)
        sp = solve()
        if kind != "none":
            how = {"air": "equilibrium with air (assumed: the analysis has no redox species; set the redox "
                          "state on the card for a reducing fluid)" if arg == "assumed" else "equilibrium with air",
                   "log_fo2": "the log fO2 given",
                   "eh": "the Eh given", "pe": "the pe given"}.get(
                kind, f"dissolved {analysis.SOLUTES_LABEL(arg) if kind == 'couple' else ''}")
            notes.append(f"Redox state from {how}: log fO2 {sp.log_fo2:.1f}, Eh {sp.eh_volts:+.2f} V "
                         f"at {fluid.measured_t_c:g} °C, where the fluid was measured.")
        equivalents = sum(abs(analysis.SOLUTES[n][0]) * m for n, m in molal.items()) or 1.0
        off = sp.charge_imbalance / equivalents * 2.0         # relative to the mean of the two sides
        ion = fluid.charge_balance
        if ion == "auto":
            ion = analysis.balance_ion(molal, sp.charge_imbalance) if abs(off) > 1e-6 else None
        if ion in (None, "none"):
            if abs(off) > 0.05:
                notes.append(f"The analysis is out of charge balance by {100 * abs(off):.0f}% "
                             f"({'cations' if off > 0 else 'anions'} in excess) and was used as given.")
            return sp, notes
        sp = solve(ion)
        before, after = molal[ion], sp.totals[ion]
        change = (after - before) / before
        z = db.species[ion].charge if ion in db.species else None
        notes.append(f"Charge balance closed on {pretty_species(ion, z)}: {before:.4g} to {after:.4g} "
                     f"mol/kg ({100 * change:+.1f}%).")
        if abs(change) > 0.10:
            notes.append(f"That is a large change to {pretty_species(ion, z)}; check the analysis.")
        return sp, notes

    # ---- the march along the path ---------------------------------------------------------------
    def _march(self, system: System, bulk0: dict, points: list[tuple[float, float]], sc: Scenario,
               mode: str, tick, notes: list[str], mix: Speciation | None = None,
               sp0: Speciation | None = None) -> dict:
        """The library's reaction path, with reaction progress counting the steps of the card: the same
        closed-system, flow-through and flush rules as every other path (see ``path.py``)."""
        db = self.db
        n = len(points)
        last = max(n - 1, 1)
        step = sc.duration_s / last if sc.kinetics else 1.0      # reaction progress per step
        if sc.sinking:                                           # progress is the depth fallen, m
            step = (depth_m(sc.p_end_bar) - depth_m(sc.p_start_bar)) / last
        blocked = {b.lower() for b in sc.blocked_minerals} | set(ALWAYS_EXCLUDED)
        suppress = [name for name, kind in zip(system.net.phase_names, system.net.phase_kind)
                    if kind == Kind.MINERAL and (name.lower() in blocked or not sc.minerals_form)]
        self._marine = marine_water(db, sc, sp0) if sc.seawater_rates and sp0 is not None else None
        self._column = None
        self._column_cache = {}
        if self._marine is not None and sc.burial:
            self._marine = self._burial_water(sc, self._marine, notes)
        elif self._marine is not None and sc.water_profile:
            self._marine = lambda p_bar: sc.profile_at(depth_m(p_bar))[1:]
            z = [row[0] for row in sc.water_profile]
            note = (f"Calcite and aragonite saturation from the marine carbonate system (Lueker et al. 2000 K1 and "
                    f"K2, Mucci 1983 solubility, Millero 1995 pressure terms, as PyCO2SYS), with the temperature, "
                    f"salinity, alkalinity and DIC of the card's water profile ({len(z)} depths, {z[0]:g} to "
                    f"{z[-1]:g} m, linear between them), and the rates use it.")
            if note not in notes:
                notes.append(note)
        elif self._marine is not None:
            s, ta, dic = self._marine
            note = (f"Calcite and aragonite saturation from the marine carbonate system (Lueker et al. 2000 K1 and "
                    f"K2, Mucci 1983 solubility, Millero 1995 pressure terms, as PyCO2SYS): salinity {s:.2f}, "
                    f"alkalinity {ta * 1e6:.0f} and DIC {dic * 1e6:.0f} umol/kg, and the rates use it.")
            if note not in notes:
                notes.append(note)
        reactants = self._reactants(system, sc, self._reactant_names(sc), n, notes)
        if mix is not None:          # the second fluid, per kg of its water, as one more reactant
            totals = bulk_over(system, mix) if (sc.redox_apart or sc.sulfate_apart) else mix.component_totals
            composition = {k: v for k, v in totals.items() if k in system.basis}
            reactants.append(Reactant(f"mix:{sc.mix_with}", composition, sc.mix_ratio,
                                      (sc.mix_ratio / (last * step), 0.0, 0.0)))
        if sc.evaporating:           # water taken away, evenly in the logarithm of the concentration
            reactants.append(_Evaporation("evaporation", {WATER: -WATER_MOLES_PER_KG},
                                          1.0 - 1.0 / sc.evaporate, factor=sc.evaporate, steps=last))
        split: dict[float, tuple] = {}
        separate = self._separator(system, sc, split) if sc.follow_phase != "whole" else None
        path = ReactionPath(system, bulk0, reactants=reactants, separate=separate,
                            temperature=lambda xi: sc.tp(xi / (last * step))[0],
                            pressure=lambda xi: sc.tp(xi / (last * step))[1],
                            suppress_minerals=suppress, flow_through=mode == "flow_through",
                            flush=sc.flush_fraction if mode == "flush" else 0.0,
                            zoned=sc.zoned_solids,
                            # a sinking shell's mass is the result: at the general 0.03 the foram example ended
                            # 0.27 ug (5% of what dissolved) from its value as the tolerance goes to zero;
                            # 3e-4 brings that to about 0.03 ug, at about 4 times the run time
                            kinetic_tol=SINKING_KINETIC_TOL if sc.sinking else BURIAL_KINETIC_TOL if sc.burial else 0.03)

        xis = [f * last * step for f in sc.fractions()]
        where = {round(x, 9): i for i, x in enumerate(xis)}

        def failed(xi, exc):
            t, p = points[where.get(round(xi, 9), min(int(round(xi / step)), n - 1))]
            notes.append(f"No equilibrium found at {t:.0f} C and {p:.0f} bar ({exc}); that point is "
                         f"left blank.")

        solved = path.run(xis, on_failure=failed, progress=tick, guess=sp0)
        kinetic = [r for r in reactants if r.kinetic]
        run = _pack([None if pt is None else self._record(db, pt, kinetic, sc.energy) for pt in solved])
        if sc.sinking and kinetic:
            run["sink_days"] = self._sink_days(kinetic, run, step)
        if self._marine is not None:                 # the saturation the rates see, at each point
            for mineral in ("calcite", "aragonite"):
                if mineral in run.get("saturation", {}):
                    seen = marine_log_omega(self._marine, mineral)
                    run["saturation"][mineral] = [
                        v if (w := seen(t, p)) is None else _sig(w)
                        for (t, p), v in zip(points, run["saturation"][mineral])]
        if self._column is not None and sc.bioturbation:
            self._bioturbate(sc, kinetic, run, notes)
        add_partition(run, sc)
        if separate is not None:
            run["split"] = [split.get(round(x, 9)) for x in xis]
        if sc.isotopes and mode == "flush":
            note = "Isotopes are not followed in flush mode yet (the fluid that leaves takes its δ with it)."
            if note not in notes:
                notes.append(note)
        elif sc.isotopes:
            run["isotopes"] = self._isotopes(sc, bulk0, reactants, solved, points, notes)
        return run

    def _burial_water(self, sc: Scenario, bottom: tuple[float, float, float], notes: list[str]):
        """The marine water a buried test meets, as a function of the pore pressure: the salinity of the bottom
        water (the water profile at the seafloor, else the card's water), and the alkalinity and DIC of the
        pore-water profile at that depth below the seafloor, or of the bottom water without one."""
        seafloor = depth_m(sc.p_start_bar)
        if sc.profile_ok():
            bottom = sc.profile_at(seafloor)[1:]
        s = bottom[0]
        src = (f"the card's water profile at the seafloor ({seafloor:.0f} m)" if sc.profile_ok()
               else "the card's water")
        if sc.sediment_column:
            from ..porewater import solve_column
            sed = sc.sediment()
            col = solve_column(sed, s, sc.tp(0.0)[0], sc.p_start_bar, bottom[1], bottom[2],
                               depth_cm=max(sc.burial_depth_cm, 10.0, 2.0 * (sc.mixed_layer_cm or 0.0)))
            self._column = (col, s)
            show = [z for z in (0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0) if z <= col.z_cm[-1]]
            omegas = ", ".join(f"{float(np.interp(z, col.z_cm, col.omega)):.3f} at {z:g} cm" for z in show)
            note = (f"Pore water from the sediment (the steady diffusion-reaction model of Hales and Emerson 1997, "
                    f"GCA 61, 501): calcite {sed.caco3_wt_pct:g} wt%, porosity {sed.porosity:g}, dissolving at "
                    f"{sed.k_pct_day:g}% per day x (1 - Omega)^{sed.n:g}; O2 consumed {sed.o2_flux_umol_cm2_yr:g} "
                    f"umol/cm2/yr over an e-folding depth of {sed.resp_depth_cm:g} cm, {sed.beta:g} CO2 per O2; "
                    f"bottom water of {src}. Calcite Omega {omegas}; the sediment dissolves "
                    f"{col.flux_umol_cm2_yr:.3g} umol CaCO3 per cm2 per year. The buried shells dissolve at the "
                    f"same rate constant per mass as the sediment's calcite (aragonite on its own saturation state), "
                    f"an assumption: Hales and Emerson find the Ceara Rise calcite mostly in the 8-64 um fraction, "
                    f"finer than a foram test.")
            water = lambda p_bar: (s, *col.at(sc.burial_cm(p_bar)))                  # noqa: E731
        elif sc.porewater_at(0.0) is not None:
            z = [row[0] for row in sc.porewater_profile]
            note = (f"Buried test: calcite and aragonite saturation from the marine carbonate system (Lueker et al. "
                    f"2000 K1 and K2, Mucci 1983 solubility, Millero 1995 pressure terms, as PyCO2SYS), with the "
                    f"temperature and salinity of {src} and the alkalinity and DIC of the card's pore-water profile "
                    f"({len(z)} depths, {z[0]:g} to {z[-1]:g} cm below the seafloor, linear between them, held "
                    f"at its ends); the rates use it.")
            water = lambda p_bar: (s, *sc.porewater_at(sc.burial_cm(p_bar)))          # noqa: E731
        else:
            note = (f"Buried test: no pore-water profile on the card, so the pore water is the bottom water of "
                    f"{src} all the way down (salinity {s:.2f}, alkalinity {bottom[1] * 1e6:.0f} and DIC "
                    f"{bottom[2] * 1e6:.0f} umol/kg). Real pore water changes with depth as organic matter is "
                    f"respired and carbonate dissolves, so this is a bound, not a prediction: measured pore water "
                    f"(porewater_profile) is needed for the sediment's own effect.")
            water = tuple(bottom)
        notes.append(f"Burial: {sc.burial_depth_cm:g} cm at {sc.sedimentation_cm_kyr:g} cm per thousand years, "
                     f"{sc.burial_kyr:g} thousand years; the test is taken as held at its depth in the sediment "
                     f"(no bioturbation or compaction) and the pore pressure as hydrostatic.")
        notes.append(note)
        return water

    def _column_omega(self, sc: Scenario, mineral: str) -> tuple[np.ndarray, np.ndarray]:
        """log Omega of calcite or aragonite in the sediment column's pore water on a fine grid of depth below
        the seafloor (cm): the column's nodes and 3001 even steps, computed once per run."""
        col, salinity = self._column
        cache = self._column_cache
        key = (id(col), mineral.lower())
        if key not in cache:
            t_c, p_bar = sc.tp(0.0)
            z = np.unique(np.concatenate([col.z_cm, np.linspace(0.0, col.z_cm[-1], 3001)]))
            ta = np.interp(z, col.z_cm, col.ta)
            dic = np.interp(z, col.z_cm, col.dic)
            cache[key] = (z, np.array([math.log10(getattr(marine.solve(salinity, t_c, p_bar, a, d),
                                                          f"omega_{mineral.lower()}")) for a, d in zip(ta, dic)]))
        return cache[key]

    def _bioturbate(self, sc: Scenario, kinetic: list, run: dict, notes: list[str]) -> None:
        """The mean mass left in the buried shells when biodiffusion mixes the top of the sediment
        (porewater.mixed_mass_left), at each depth of the burial run, as kinetic "mixed:" series."""
        from ..porewater import mixed_mass_left
        k_yr = sc.sediment().k_per_s() * 365.25 * 86400.0
        w = sc.sedimentation_cm_kyr / 1000.0
        depths = [sc.burial_depth_cm * f for f in sc.fractions()]
        said = []
        for r in kinetic:
            mineral = (r.mineral or "").lower()
            if mineral not in ("calcite", "aragonite"):
                continue
            z, log_omega = self._column_omega(sc, mineral)
            omega = 10.0 ** log_omega
            lam = k_yr * np.clip(1.0 - omega, 0.0, None) ** sc.sediment_n
            left = mixed_mass_left(z, lam, w, sc.biodiffusion_cm2_yr, sc.mixed_layer_cm)
            run.setdefault("kinetic", {})[f"mixed:{r.name}"] = [_sig(100.0 * float(np.interp(d, z, left)))
                                                                for d in depths]
            below = float(np.interp(sc.mixed_layer_cm, z, left))
            said.append(f"{r.name} {100.0 * below:.3g}%")
        if said:
            notes.append(f"Bioturbation: biodiffusion {sc.biodiffusion_cm2_yr:g} cm2/yr through a {sc.mixed_layer_cm:g} cm "
                         f"mixed layer, burial {sc.sedimentation_cm_kyr:g} cm/kyr (the 'left, mixed' series on the Rates "
                         f"tab): the mean mass left in the tests at the base of the mixed layer is "
                         + ", ".join(said) + ". This is the mean over many tests (each loses mass in proportion to its "
                         "mass, so the mean follows the biodiffusion equation exactly); single tests scatter about it.")

    @staticmethod
    def _sink_days(kinetic: list, run: dict, step: float) -> dict[str, list]:
        """Days since the start for each sinking reactant at each depth: the sum of step / speed, with the
        speed from its mass at both ends of the step."""
        out = {}
        for r in kinetic:
            left = run.get("kinetic", {}).get(f"left:{r.name}") or []
            days, t = [], 0.0
            for i, pct in enumerate(left):
                if i:
                    prev = left[i - 1]
                    ws = [r.speed(r.amount * (1.0 - (x or 0.0) / 100.0)) for x in (prev, pct)]
                    t += step * 0.5 * (1.0 / ws[0] + 1.0 / ws[1]) / 86400.0
                days.append(t)
            out[r.name] = days
        return out

    def _isotopes(self, sc: Scenario, bulk0: dict, reactants: list, solved: list, points: list,
                  notes: list[str]) -> dict[str, list]:
        """δ18O, δ13C, δ34S of the fluid and of each mineral, and 87Sr/86Sr of the fluid, at each point (see
        isotopes.py), as {"d18O:water": [...], "d18O:quartz": [...], "87Sr/86Sr:fluid": [...]}."""
        db = self.db
        given = {k.lower(): v for k, v in sc.isotope_inputs.items()}
        used: list[str] = []
        fluid_sr = bulk0.get("Sr+2", 0.0)
        tracker = isotopes.Tracker(db, self._isotope_source(sc.fluid, given.get("fluid", {}), fluid_sr, used,
                                                           "the fluid"), bulk0)
        sources = {}
        for card, r in zip(sc.reactants, reactants):
            sources[r.name] = self._isotope_source(
                card["name"], given.get(card["name"].lower(), given.get(r.name.lower(), {})), 0.0, used, r.name, r)
        for r in reactants[len(sc.reactants):]:
            if r.name.startswith("mix:"):
                sources[r.name] = self._isotope_source(r.name[4:], given.get("mix", {}), r.composition.get("Sr+2", 0.0),
                                                       used, "the second fluid")
        n = len(points)
        out: dict[str, list] = {}
        done = {r.name: 0.0 for r in reactants}
        for i, pt in enumerate(solved):
            if pt is None:
                continue
            t = pt.temperature_c
            for r in reactants:
                now = pt.reacted.get(r.name, 0.0)
                step, done[r.name] = now - done[r.name], now
                if step == 0:
                    continue
                if r.name == "evaporation":
                    tracker.evaporate(-step * r.composition.get(WATER, 0.0), t)
                elif r.name in sources:
                    tracker.add(r.composition, sources[r.name], step)
            cl = pt.speciation.component_totals.get("Cl-", 0.0)
            vented = getattr(pt, "before_vent", None)
            gas_deltas, gas_moles = {}, {}
            if vented is not None:              # the gas, in equilibrium with the fluid, then leaves with its δ
                gas_deltas = tracker.point(vented, t, cl)
                gas_moles = {e: c.moles for e, c in tracker.prev.items()}
            deltas = tracker.point(pt.state, t, cl)
            for e, by in gas_deltas.items():
                for carrier, d in by.items():
                    if carrier.endswith("(g)"):
                        deltas[e][carrier] = d
            row = {}
            for e, by in deltas.items():
                key = isotopes.SYSTEMS[e]
                for carrier, d in by.items():
                    if carrier in ("CO2", "H2S", "other S", "organic C"):
                        continue
                    if e == "H" and carrier != "water" and carrier in tracker.frac.hydrous:
                        continue                          # it only echoes the water's δD
                    if (carrier.endswith("(g)") or carrier in ("H2", "CH4")) and \
                            max(tracker.prev[e].moles.get(carrier, 0.0),
                                gas_moles.get(e, {}).get(carrier, 0.0)) < 1e-9:
                        continue                          # a trace of gas, or of H2 or methane
                    row[f"{key}:{carrier}"] = d
            ratio = tracker.sr_fluid_ratio
            if ratio is not None:
                row["87Sr/86Sr:fluid"] = ratio
            for k, v in row.items():
                out.setdefault(k, [None] * n)[i] = round(float(v), 6 if k.startswith("87") else 3)
        said: list[str] = []
        if used:
            said.append("Isotopes: starting values not given on the card were taken as " + "; ".join(used) + ".")
        said.append("Isotopes are in equilibrium among the fluid and the minerals at each step (oxygen: Vho and others "
                     "2019; carbon: Ohmoto and Rye 1979; sulfur: Ohmoto and Rye 1979, Ohmoto and Lasaga 1982); "
                     "δ18O and δ13C of carbonates against VSMOW and VPDB, δ34S against VCDT. Strontium is carried "
                     "with the fluid only (minerals are taken to keep none). δD (VSMOW) of the water follows evaporation "
                     "(liquid-vapour fractionation of Horita and Wesolowski 1994), mixing and phase separation.")
        if any(k.split(":", 1)[1].endswith("(g)") for k in out):
            said.append("Isotopes (gas): the gas is in isotopic equilibrium with the liquid. Steam takes the water's "
                        "liquid-vapour fractionation (Horita and Wesolowski 1994); CO2 gas its 18O fractionation from "
                        "water (Brenninkmeijer and others 1983) and 13C from dissolved CO2 (Mook 1986); H2 and CH4 "
                        "their D/H from water (Horibe and Craig 1995). Gas that is vented or boiled off takes its own "
                        "isotopes with it. H2S gas has the same δ34S as dissolved H2S.")
        frac = tracker.frac
        if frac.h_sources:
            said.append("Isotopes (dD): mineral-water D/H from " + "; ".join(
                f"{src} for {', '.join(sorted(names))}" for src, names in sorted(frac.h_sources.items()))
                + ". Measured D/H factors disagree by 20 permil or more between studies (Chacko and others 2001), "
                  "so mineral δD is good to about that.")
        if frac.h_bonded:
            said.append("Isotopes (dD): " + ", ".join(sorted(frac.h_bonded)) + " hold strongly hydrogen-bonded OH, "
                        "which takes up less deuterium than the general equation says (Chacko and others 2001): "
                        "their δD is probably too high.")
        if frac.below:
            said.append("Isotopes (dD): below their calibrated range, held at their value at its lower end: "
                        f"{', '.join(sorted(frac.below))}.")
        if frac.hydrous:
            said.append("Isotopes (dD): no D/H factor of their own (hydrogen as molecular water or in an oxyanion), "
                        "so they take the water's δD: " + ", ".join(sorted(frac.hydrous)) + ".")
        for e, names in sorted(tracker.frac.analogues.items()):
            said.append(f"Isotopes ({isotopes.SYSTEMS[e]}): no fractionation of their own for "
                         f"{', '.join(sorted(names))}, so those analogues are used.")
        if tracker.frac.beyond:
            said.append("Isotopes: fractionations used above their calibrated range: "
                        f"{', '.join(sorted(tracker.frac.beyond))}.")
        notes.extend(n for n in said if n not in notes)
        return out

    def _isotope_source(self, name: str, given: dict, sr_moles: float, used: list[str], label: str,
                        reactant: Reactant | None = None) -> isotopes.Source:
        """Starting δ values and Sr of the fluid, the second fluid or a reactant: the card's, or defaults."""
        key = name.lower()
        db = self.db
        rock = rocks.find(name) if reactant is not None else None
        if reactant is None:                          # a fluid: per kg of its water
            base = dict(ISOTOPE_FLUIDS.get(key, ISOTOPE_FLUIDS["seawater"]))
            sr_unit = "mg/kg"
        elif rock is not None:
            base = dict(ISOTOPE_ROCKS.get(rock.key, ISOTOPE_ROCKS["basalt_glass"]))
            sr_unit = "ppm"
        else:
            el = db.species[reactant.name].elements if reactant.name in db.species else {}
            base = ({"d18O": 29.0, "d13C": 0.0} if el.get("C") and el.get("O")
                    else {"d13C": -8.5} if el.get("C")
                    else {"d18O": 9.5, "d34S": 21.0} if el.get("S") and el.get("O", 0) >= 4 * el["S"]
                    else {"d34S": 0.0} if el.get("S") else {"d18O": 6.0})
            if el.get("H"):
                base["dD"] = -60.0                   # an illustrative hydrous mineral
            sr_unit = "ppm"
        defaults = {k: v for k, v in base.items() if k not in given}
        merged = {**base, **given}
        if sr_moles > 0 and "Sr" not in given:        # the fluid's own analysis has Sr
            merged.pop("Sr", None)
            defaults.pop("Sr", None)
        if defaults:
            used.append(f"{label}: " + ", ".join(
                f"{k} {v:g}" + (" " + sr_unit if k == "Sr" else "‰" if k.startswith("d") else "")
                for k, v in defaults.items()))
        if "Sr" in merged:
            if reactant is None:
                sr_moles = merged["Sr"] / 1000.0 / isotopes.SR_GRAMS_PER_MOLE
            else:
                grams = 1.0 if rock is not None else (db.molecular_weight(reactant.name) or 0.0)
                sr_moles = merged["Sr"] * 1e-6 * grams / isotopes.SR_GRAMS_PER_MOLE
        return isotopes.Source({k: v for k, v in merged.items() if k.startswith("d")}, sr_moles,
                               merged.get("87Sr/86Sr"))

    def _separator(self, system: System, sc: Scenario, record: dict):
        """The path's phase-separation hook when the card follows the brine or the vapour: where the fluid
        splits (NaCl-H2O, by its chloride), the other phase leaves.  Water goes by the lever rule; chloride
        and every other solute in proportion to the salt in each phase; dissolved gases (neutral species
        with a gas of the same formula) with the water, as they do near the critical point, where gases
        partition about evenly between the two phases per kg of water.  Minerals stay with the brine and a
        separate gas phase goes with the vapour.  ``record`` gets, for each xi,
        (phase state before the split, kg of fluid that left)."""
        net = system.net
        gases = {n[:-3] for n in net.phase_names if n.endswith("(g)")}
        brine = sc.follow_phase == "brine"
        gone = [0.0]

        def separate(xi, state):
            spec = state.speciation
            x = salinity_from_chloride(spec.component_totals.get("Cl-", 0.0))
            ps = phase_state(spec.temperature_c, spec.pressure_bar, x)
            if not ps.separated:
                record[round(xi, 9)] = (ps, gone[0])
                return None
            w = state.water_kg
            share_w = ps.vapour_mass * (1.0 - ps.x_vap) / (1.0 - x)       # of the water, in the vapour
            share_s = ps.vapour_mass * ps.x_vap / x                         # of the salt, in the vapour
            if not brine:
                share_w, share_s = 1.0 - share_w, 1.0 - share_s
            fluid_kg = w / (1.0 - x)
            gone[0] += fluid_kg * (ps.vapour_mass if brine else 1.0 - ps.vapour_mass)
            record[round(xi, 9)] = (ps, gone[0])
            out = {WATER: share_w * w * WATER_MOLES_PER_KG}
            for name, st in spec.species.items():
                if name == WATER or st.molality <= 0:
                    continue
                volatile = name in gases and self.db.species[name].charge == 0
                moles = (share_w if volatile else share_s) * st.molality * w
                for comp, c in _composition_row(system, name).items():
                    out[comp] = out.get(comp, 0.0) + c * moles
            # the vapour moves on without the minerals; a separate gas phase goes with the vapour
            left = dict(state.gas) if brine else dict(state.minerals)
            if not brine:
                for members in state.solid_solutions.values():
                    left.update(members)
            for name, moles in left.items():
                for comp, c in _composition_row(system, name).items():
                    out[comp] = out.get(comp, 0.0) + c * moles
            return out

        return separate

    def _uncertainty(self, sc: Scenario, modes: list[str], runs: dict[str, dict], progress: Progress
                     ) -> list[str]:
        """Run the card ``sc.uncertainty_runs`` more times with perturbed log K (see ``_sample``), on
        all but one processor, and attach the spread of the results to ``runs`` as ``bands``.  Returns
        notes on the range and on minerals the uncertainty adds or removes."""
        n = sc.uncertainty_runs
        samples: dict[str, list[dict]] = {m: [] for m in modes}
        sigmas: list[float] = []

        def take(out):
            for mode, packed in out["runs"].items():
                if packed is not None:
                    samples[mode].append(packed)
            sigmas.extend(out["sigma"])

        workers = min(n, max((os.cpu_count() or 1) - 1, 1))
        pool = self._sample_pool(workers) if workers > 1 else None
        if pool is None:
            for j in range(n):
                progress(j / n, f"Uncertainty run {j + 1} of {n}")
                take(self._sample(sc, modes, j))
        else:
            card = sc.to_dict()
            futures = [pool.submit(_sample_in_worker, str(self.data_dir), card, modes, j) for j in range(n)]
            for done, fut in enumerate(as_completed(futures), start=1):
                progress(done / n, f"Uncertainty runs: {done} of {n} done")
                take(fut.result())
        notes = []
        for mode, run in runs.items():
            got = samples[mode]
            run["bands"] = _bands(run, got)
            run["band_runs"] = len(got)
            if not got:
                continue
            where = f" ({MODE_LABELS[mode].lower()})" if len(runs) > 1 else ""

            def formed(r, name):
                return any(v and v > 1e-6 for v in r["minerals"].get(name, ()))

            central = [m for m in run["minerals"] if formed(run, m)]
            extra = sorted({m for r in got for m in r["minerals"] if m not in central and formed(r, m)})
            some = [(m, sum(formed(r, m) for r in got)) for m in central]
            if extra:
                notes.append(f"Within the log K uncertainty{where}, these minerals also form in some runs: " +
                             ", ".join(f"{pretty_mineral(m)} ({sum(formed(r, m) for r in got)} of {len(got)})"
                                       for m in extra) + ".")
            shaky = [f"{pretty_mineral(m)} ({k} of {len(got)})" for m, k in some if k < len(got)]
            if shaky:
                notes.append(f"Within the log K uncertainty{where}, these minerals do not form in every run: "
                             + ", ".join(shaky) + ".")
        lost = sum(n - len(v) for v in samples.values())
        sig = sorted(sigmas)
        notes.append(f"Shaded ranges: the middle 90% of {n} runs with every log K shifted at random by "
                     f"{sig[0]:.2f} to {sig[-1]:.2f} log units (one standard deviation, larger where water "
                     f"ionization is reproduced less well)." if sig else "")
        if lost:
            notes.append(f"{lost} of the uncertainty runs did not converge and are left out of the range.")
        return [x for x in notes if x]

    def _sample(self, sc: Scenario, modes: list[str], j: int) -> dict:
        """Uncertainty run ``j`` of a card: every log K (aqueous species, minerals, gases) shifted by its
        own standard-normal draw times ``validity.logk_sigma`` at each point.  A draw is kept along the
        whole path, as a database error would be, and depends only on ``j``, so a card always gives
        the same range.  Returns {"runs": {mode: packed run, or None if it failed}, "sigma": [...]}."""
        key = json.dumps(sc.to_dict(), sort_keys=True)
        if self._prepared is None or self._prepared[0] != key:
            self._prepared = (key, self._prepare(sc, lambda f, m: None))
        sp0, _, _, mix, system, bulk0 = self._prepared[1]
        db, net, points = self.db, system.net, sc.points()
        cache: dict[tuple, float] = {}

        def sigma(t_c, p_bar):
            k = (round(t_c, 6), round(p_bar, 6))
            if k not in cache:
                cache[k] = validity.logk_sigma(db, t_c, p_bar)
            return cache[k]

        rng = np.random.default_rng([BAND_SEED, j])
        dep = rng.standard_normal(len(net.dep_names))
        # polymorphs (same formula: calcite and aragonite, quartz and its relatives) share one draw: their
        # differences are known far better than their absolute values
        _, group = np.unique(np.round(net.nu_phase, 6), axis=0, return_inverse=True)
        phase = rng.standard_normal(int(group.max()) + 1)[group.ravel()]
        if "H2O(g)" in net.phase_names:          # steam against liquid water: the steam tables, exact
            phase[net.phase_names.index("H2O(g)")] = 0.0
        system.perturb(dep, phase, sigma)
        out: dict[str, dict | None] = {}
        try:
            for mode in modes:
                try:
                    out[mode] = self._march(system, bulk0, points, sc, mode,
                                            lambda i, total: None, [], mix, sp0)
                except Exception:                        # a draw the solver cannot follow: left out
                    out[mode] = None
        finally:
            system.perturb()
        return {"runs": out, "sigma": list(cache.values())}

    def _sample_pool(self, workers: int):
        """Worker processes for uncertainty runs, started once (spawned: each loads the data itself)."""
        if self._pool is None or self._pool_size != workers:
            if self._pool is not None:
                self._pool.shutdown(wait=False, cancel_futures=True)
            try:
                self._pool = ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn"))
                self._pool_size = workers
            except (OSError, NotImplementedError, ValueError):
                self._pool = None
        return self._pool

    def _record(self, db, point: PathPoint, kinetic: list | None = None, energy: bool = False) -> dict:
        state = point.state
        spec = state.speciation
        elements: dict[str, float] = {}
        species = {}
        for name, st in spec.species.items():
            species[name] = st.molality
            sp = db.species.get(name)
            if sp is None:
                continue
            for el, k in sp.elements.items():
                if el not in ("H", "O"):
                    elements[el] = elements.get(el, 0.0) + k * st.molality
        minerals, gas = {}, {}                           # flow-through: everything left behind so far
        for name, moles in point.removed.items():
            target = gas if name.endswith("(g)") else minerals
            target[name] = target.get(name, 0.0) + moles
        for name, moles in state.minerals.items():
            minerals[name] = minerals.get(name, 0.0) + moles
        for name, moles in state.gas.items():
            gas[name] = gas.get(name, 0.0) + moles
        composition = {}                                 # mole fraction of each endmember
        for name, members in state.solid_solutions.items():
            total = sum(members.values())
            minerals[name] = minerals.get(name, 0.0) + total
            for member, moles in members.items():
                composition[f"{name}:{member}"] = moles / total if total > 0 else 0.0
        # zoned (or flow-through) solid solutions: the mean composition of everything formed so far, earlier
        # zones included; the composition above is then that of the outermost zone, kept as "rim"
        for name, zones in getattr(point, "removed_solutions", {}).items():
            members = dict(zones)
            for member, moles in state.solid_solutions.get(name, {}).items():
                members[member] = members.get(member, 0.0) + moles
            total = sum(members.values())
            if total <= 0:
                continue
            for member, moles in members.items():
                key = f"{name}:{member}"
                if key in composition:
                    composition[f"rim {key}"] = composition[key]
                composition[key] = moles / total
        rates = {}                                       # kinetic reactants: rate and share still there
        for r in kinetic or ():
            left = r.amount - point.reacted.get(r.name, 0.0)
            if r.mineral:
                minerals[r.mineral] = minerals.get(r.mineral, 0.0) + max(left, 0.0)
            rates[f"rate:{r.name}"] = point.rates.get(r.name, 0.0)
            rates[f"left:{r.name}"] = 100.0 * max(left, 0.0) / r.amount
        phases = {"salinity": 100.0 * salinity_from_chloride(spec.component_totals.get("Cl-", 0.0))}
        return {"energy": catabolic.energies(db, spec, state.water_kg) if energy else {}, "kinetic": rates, "composition": composition, "phases": phases, "pH": spec.ph, "ionic_strength": spec.ionic_strength, "net_acidity": net_acidity(db, spec), "water_kg": state.water_kg,
                "log_fO2": spec.log_fo2, "Eh": spec.eh_volts,
                "log_aw": spec.log_a_water, "species": species,
                "log_a": {n: spec.species[n].log_activity for n in spec.basis_names
                          if n in spec.species and n not in (WATER, PROTON)}, "elements": elements,
                "minerals": minerals, "gas": gas, "saturation": dict(spec.saturation),
                "warnings": list(spec.warnings), "sorbed": dict(state.sorbed),
                "surface_potential_mV": state.surface_potential_mv}


def add_partition(run: dict, sc: Scenario) -> None:
    """Partition coefficients along a run, L/kg: what each clay holds of an element per kg of clay over the
    element's dissolved molality (the clays share one exchanger, so each holds in proportion to its exchange
    capacity), and the same for the Kd solid.  Stored as run["partition"]["Pb|montmorillonite"]."""
    clays = sc.clay_grams()
    sorb = sorption_for(sc)
    sorbed, elements = run.get("sorbed") or {}, run.get("elements") or {}
    if not sorbed or not (clays or sorb.kd_solid_kg > 0):
        return
    n = len(next(iter(sorbed.values())))
    edge_of = {p: c for c, p in sorption_mod.EDGE_PREFIX.items()}
    edge: dict[tuple[str, str], list] = {}             # (clay, element) -> moles on its strong edge sites
    for key, vals in sorbed.items():
        m = re.match(r"([A-Z][a-z]+)_sO([A-Z][a-z]?)", key)
        if m and m.group(1) in edge_of:
            acc = edge.setdefault((edge_of[m.group(1)], m.group(2)), [0.0] * n)
            for i, v in enumerate(vals):
                acc[i] = None if v is None or acc[i] is None else acc[i] + v
    held: dict[str, list] = {}                         # element -> moles on the exchanger at each point
    for key, vals in sorbed.items():
        m = re.fullmatch(r"([A-Z][a-z]?)\w*?X(\d*)", key)
        if key.endswith(" (Kd)") or key.startswith("Hfo_") or key.split("_")[0] in edge_of or not m:
            continue
        el = m.group(1)
        acc = held.setdefault(el, [0.0] * n)
        for i, v in enumerate(vals):
            acc[i] = None if v is None or acc[i] is None else acc[i] + v
    out: dict[str, list] = {}

    def ratio(a, d, per_kg):
        return None if a is None or not d or d <= 0 else _sig(a / per_kg / d)
    for el in sorted(set(held) | {el for _, el in edge}):
        dissolved = elements.get(el)
        if not dissolved:
            continue
        for clay, grams in clays.items():
            cec = sorption_mod.clays()[clay].cec_eq_per_kg
            ex = held.get(el, [0.0] * n)
            on_edge = edge.get((clay, el), [0.0] * n)
            # its share of the exchanger per kg of clay, plus its own edge sites per kg of clay
            out[f"{el}|{clay}"] = [None if a is None or b is None else
                                   ratio(a * grams / 1000.0 * cec / sorb.exchange_eq + b, d, grams / 1000.0)
                                   for a, b, d in zip(ex, on_edge, dissolved)]
    for key, moles in sorbed.items():
        if key.endswith(" (Kd)") and sorb.kd_solid_kg > 0:
            el = key[:-5]
            if elements.get(el):
                out[f"{el}|{sc.kd_medium}"] = [ratio(a, d, sorb.kd_solid_kg) for a, d in zip(moles, elements[el])]
    if out:                                            # heavy metals first, then the major cations
        first = ("Pb", "Cu", "Zn", "Cd", "Ni", "Hg", "As", "Cr")
        rank = lambda k: (first.index(k.split("|")[0]) if k.split("|")[0] in first else len(first), k)  # noqa: E731
        run["partition"] = {k: out[k] for k in sorted(out, key=rank)}


def clay_notes(sc: Scenario) -> list[str]:
    """What the clays and the partition coefficients on the card stand for, with their sources."""
    notes = []
    clays = sc.clay_grams()
    if clays:
        table = sorption_mod.clays()
        parts = [f"{c} {table[c].cec_eq_per_kg * 1000:g} meq/kg ({table[c].sample})" for c in clays]
        notes.append(f"The clays carry {sc.clay_meq:.3g} meq of exchange sites per kg of water ({'; '.join(parts)}; "
                     "kaolinite and montmorillonite from the Clay Minerals Society Source Clays, van Olphen and Fripiat "
                     "1979; illite du Puy from the PSI clay sorption model, Nagra NTB 23-05). All clays use phreeqc.dat's "
                     "Gaines-Thomas exchange constants (Ni and Co from Bradbury and Baeyens 2009), so on the "
                     "exchange sites they differ only in capacity; the Partition coefficients tab gives each metal's "
                     "Kd on each clay.")
        edged = [c for c in clays if c in sorption_mod.EDGE_PREFIX]
        if edged and sc.clay_edges:
            notes.append(f"{' and '.join(c.capitalize() for c in edged)} also bind metals on their edge sites (2SPNE, "
                         "Bradbury and Baeyens 2005 and 2009: 2 mmol/kg of strong and 80 mmol/kg of weak amphoteric "
                         "sites, no electrostatic term). Ni and Co on illite use constants fitted to measured sorption "
                         "edges; the other metals (Zn, Cd, Pb, Cu, Mn, Fe(II), Hg) and all metals on montmorillonite use "
                         "Bradbury and Baeyens' linear free energy relation with the hydrolysis constants, good to "
                         "about 1 log unit. Only the strong sites bind metals, so above about 2 mmol of a metal per kg "
                         "of clay the edges fill and exchange takes over; constants are for 25 C. Kaolinite has "
                         "exchange sites only.")
        elif edged:
            notes.append("Clay edge sites are off: the clays hold metals by exchange only, which underestimates "
                         "sorption above about pH 6.")
    if sc.kd_solid_g > 0:
        rows = sorption_for(sc).kd
        if rows:
            vals = ", ".join(f"{r.label} 10^{r.log_kd:g}" for r in rows)
            notes.append(f"Partition coefficients (L/kg, {sc.kd_medium}) from Allison and Allison (2005, U.S. EPA "
                         f"EPA/600/R-05/074), {'medians' if all(r.stat == 'median' for r in rows) else 'medians or means'}: "
                         f"{vals}. Every dissolved species of the metal is held in proportion; the reported ranges span "
                         "two to five orders of magnitude, so treat the result as a central estimate."
                         + (" With exchange sites on the card the Kd is used only for metals without an exchange "
                            "constant." if sorption_for(sc).exchange_eq > 0 else ""))
        else:
            notes.append("No metal on this card has a partition coefficient that applies (the exchange sites "
                         "already hold the others).")
    return notes


def exchanged_elements() -> set[str]:
    """Elements with an exchange constant (phreeqc.dat): Na, K, Ca, Mg ... and Mn, Fe, Cu, Zn, Cd, Pb, Al."""
    return {re.match(r"[A-Z][a-z]?", next(iter(r.reactants))).group(0)
            for r in sorption_mod.reactions() if r.kind == "exchange"}


def sorption_for(sc: Scenario) -> Sorption:
    """The card's sorbents: exchange sites (given directly and carried by the clays), the edge sites of illite and
    montmorillonite, ferric oxide, and a solid with partition coefficients.  With exchange or edge sites present
    the Kd is used only for the metals they cannot hold (so a metal is not held twice)."""
    clay_eq = sum(g / 1000.0 * sorption_mod.clays()[c].cec_eq_per_kg for c, g in sc.clay_grams().items())
    exchange_eq = sc.exchange_meq / 1000.0 + clay_eq
    edges = tuple((c, g / 1000.0) for c, g in sc.clay_grams().items() if c in sorption_mod.EDGE_PREFIX) \
        if sc.clay_edges else ()
    kd: tuple = ()
    if sc.kd_solid_g > 0:
        skip = (exchanged_elements() if exchange_eq > 0 else set()) | (sorption_mod.edge_elements() if edges else set())
        kd = sorption_mod.kd_rows(sc.kd_medium, skip=skip)
    return Sorption(exchange_eq=exchange_eq, hfo_g=sc.hfo_g, kd_solid_kg=sc.kd_solid_g / 1000.0, kd=kd, edges=edges)


def redox_notes(sc: Scenario) -> list[str]:
    """What holding redox apart and the catabolic energies mean."""
    out = []
    if sc.redox_apart:
        out.append("Redox held apart: H2, sulfide, methane, Fe(III) and nitrate each keep their own total, apart from "
                   "O2, sulfate, carbonate, Fe(II) and ammonia, so no electrons pass between them, as when mixing is "
                   "faster than the redox reactions (which are slow without microbes below about 100-150 C). "
                   "Species in between (thiosulfate, polysulfides, organic acids, nitrite, N2) are left out. "
                   "Acid-base and complexing reactions still reach equilibrium.")
    elif sc.sulfate_apart:
        out.append("Sulfate held apart: sulfide keeps its own total, apart from sulfate, so sulfate is neither reduced "
                   "(by H2, Fe(II) or methane) nor made from sulfide, as when sulfate reduction is too slow without "
                   "microbes; H2, O2, Fe(III), Fe(II) and the other couples still reach equilibrium, so iron oxidation "
                   "to magnetite still makes H2. Sulfur species in between (thiosulfate, polysulfides, pyrite) are "
                   "left out.")
    if not sc.minerals_form:
        out.append("No minerals form: the fluid keeps everything it carries even where a mineral is supersaturated "
                   "(the saturation indices show which ones are).")
    if sc.energy:
        out.append("Catabolic energy: ΔG = RT ln(Q/K) of each reaction at the fluid's temperature, pressure and "
                   "activities (log K from the database's Gibbs energies), in kJ per mole of the reaction as written. "
                   "The energy available is -ΔG times the moles of reaction the limiting reactant allows, per kg of "
                   "water, holding ΔG at its starting value as McCollom and Shock (1997) did; it is an upper bound, "
                   "since ΔG shrinks as a reaction proceeds and each reaction is counted as if it had the reactants to "
                   "itself. Iron oxidation is taken to hematite.")
        if not sc.redox_apart:
            out.append("The redox couples are at equilibrium in this run, so every ΔG is close to zero; hold redox "
                       "apart on the card to keep the disequilibrium the fluids bring.")
    return out


def reliability_notes(points: list[tuple[float, float]], rels: list[validity.Reliability],
                      varies: list[str]) -> list[str]:
    """One sentence per stretch of the path where the thermodynamics is not 'good'."""
    segments: list[list] = []                      # [level, first index, last index, worst deviation]
    for i, r in enumerate(rels):
        if r.level == "good":
            continue
        dev = abs(r.deviation) if math.isfinite(r.deviation) else float("inf")
        if segments and segments[-1][0] == r.level and segments[-1][2] == i - 1:
            segments[-1][2], segments[-1][3] = i, max(segments[-1][3], dev)
        else:
            segments.append([r.level, i, i, dev])
    notes = []
    for level, i0, i1, worst in segments:
        (t0, p0), (t1, p1) = points[i0], points[i1]
        if i0 == i1:
            where = f"At {t0:.0f} °C and {p0:.0f} bar"
        elif "temperature_c" in varies and "pressure_bar" in varies:
            where = f"From {t0:.0f} °C, {p0:.0f} bar to {t1:.0f} °C, {p1:.0f} bar"
        elif "temperature_c" in varies:
            where = f"From {min(t0, t1):.0f} to {max(t0, t1):.0f} °C at {p0:.0f} bar"
        else:
            where = f"From {min(p0, p1):.0f} to {max(p0, p1):.0f} bar at {t0:.0f} °C"
        worst_text = 99.0 if not math.isfinite(worst) else worst
        notes.append(f"{where}: " + validity.LEVEL_TEXT[level].format(worst=worst_text, tol=validity.GOOD))
    return notes


def _pack(rows: list[dict | None]) -> dict:
    """Turn a list of per-point records into one list per quantity (None where unsolved)."""
    good = [r for r in rows if r is not None]

    def column(getter, keys):
        return {k: [_sig(getter(r, k)) if r is not None else None for r in rows] for k in keys}

    species_keys = sorted({k for r in good for k, v in r["species"].items() if v > 0})
    species_keys = [k for k in species_keys if max(r["species"].get(k, 0.0) for r in good) >= 1e-12]
    element_keys = sorted({k for r in good for k in r["elements"]})
    mineral_keys = sorted({k for r in good for k, v in r["minerals"].items() if v > 0})
    gas_keys = sorted({k for r in good for k, v in r.get("gas", {}).items() if v > 1e-9})
    sat_keys = sorted({k for r in good for k, v in r["saturation"].items()
                       if math.isfinite(v) and v > -3.0})
    return {
        "properties": {
            "pH": [_sig(r["pH"]) if r else None for r in rows],
            "ionic_strength": [_sig(r["ionic_strength"]) if r else None for r in rows],
            "water_kg": [_sig(r["water_kg"]) if r else None for r in rows],
            "log_aw": [_sig(r["log_aw"]) if r else None for r in rows],
            **{k: [_sig(r.get(k)) if r else None for r in rows] for k in ("log_fO2", "Eh")
               if any(r and math.isfinite(r.get(k, math.nan)) for r in rows)},   # only with redox
            **({"net_acidity": [_sig(r.get("net_acidity")) if r else None for r in rows]}
               if any(r and r["elements"].get(m, 0.0) > 1e-6 for r in good for m in ACIDITY_METALS) else {}),
            **({"surface_potential_mV": [_sig(r.get("surface_potential_mV")) if r else None for r in rows]}
               if any(r and r.get("surface_potential_mV") is not None for r in rows) else {}),
        },
        "sorbed": column(lambda r, k: r.get("sorbed", {}).get(k, 0.0),
                         sorted({k for r in good for k, v in r.get("sorbed", {}).items() if v > 1e-15})),
        "species": column(lambda r, k: r["species"].get(k, 0.0), species_keys),
        "log_a": column(lambda r, k: r.get("log_a", {}).get(k), sorted({k for r in good for k in r.get("log_a", {})})),
        "elements": column(lambda r, k: r["elements"].get(k, 0.0), element_keys),
        "minerals": column(lambda r, k: r["minerals"].get(k, 0.0), mineral_keys),
        "gas": column(lambda r, k: r.get("gas", {}).get(k, 0.0), gas_keys),
        "kinetic": column(lambda r, k: r.get("kinetic", {}).get(k), sorted({k for r in good for k in r.get("kinetic", {})})),
        "energy": column(lambda r, k: r.get("energy", {}).get(k),
                         list(dict.fromkeys(k for r in good for k in r.get("energy", {})))),
        "phases": column(lambda r, k: r.get("phases", {}).get(k), ["salinity"]),
        "composition": column(lambda r, k: r.get("composition", {}).get(k),
                              sorted({k for r in good for k in r.get("composition", {})})),
        "saturation": column(lambda r, k: r["saturation"].get(k), sat_keys),
        "warnings": sorted({w for r in good for w in r["warnings"]}),
    }


_WORKER: "Engine | None" = None


def _sample_in_worker(data_dir: str, card: dict, modes: list[str], j: int) -> dict:
    """One uncertainty run in a worker process, with that process's own engine."""
    global _WORKER
    if _WORKER is None or str(_WORKER.data_dir) != data_dir:
        _WORKER = Engine(data_dir)
    return _WORKER._sample(Scenario.from_dict(card), modes, j)


def _phase_split(run: dict, points: list[tuple[float, float]]) -> None:
    """Brine and vapour along the path from the fluid's salinity (NaCl-H2O): the phase state of every
    point, and where the fluid splits, the vapour share and the salinity of each phase.  A point the
    chemistry could not solve takes the salinity of the nearest point that was solved, so the split shows
    even where the aqueous model gives up near the critical point."""
    sal = run["phases"]["salinity"]
    known = [i for i, v in enumerate(sal) if v is not None]
    state, share, brine, vapour = [], [], [], []
    split = run.pop("split", None)
    if split is not None:                    # following one phase: the split before it was taken
        run["phases"]["split_off_kg"] = [_sig(s[1]) if s else None for s in split]
    for i, (t, p) in enumerate(points):
        if split is not None and split[i] is not None:
            ps = split[i][0]
            state.append(ps.kind)
            share.append(_sig(100.0 * ps.vapour_mass) if ps.separated else None)
            brine.append(_sig(100.0 * ps.x_liq) if ps.separated else None)
            vapour.append(_sig(100.0 * ps.x_vap) if ps.separated else None)
            continue
        if not known:
            state.append(None)
            share.append(None), brine.append(None), vapour.append(None)
            continue
        x = sal[min(known, key=lambda k: abs(k - i))] / 100.0
        ps = phase_state(t, p, x)
        state.append(ps.kind)
        share.append(_sig(100.0 * ps.vapour_mass) if ps.separated else None)
        brine.append(_sig(100.0 * ps.x_liq) if ps.separated else None)
        vapour.append(_sig(100.0 * ps.x_vap) if ps.separated else None)
    run["phase_state"] = state
    if any(v is not None for v in share):
        run["phases"].update(vapour_share=share, brine_salinity=brine, vapour_salinity=vapour)


def phase_notes(run: dict, points: list[tuple[float, float]], mode: str = "",
                follow: str = "whole") -> list[str]:
    """Where the fluid splits into brine and vapour (NaCl-H2O, Driesner and Heinrich 2007), or meets
    halite, and where the path leaves the table.  ``follow`` is the card's follow_phase."""
    state = run.get("phase_state", [])
    where = f" ({mode.lower()})" if mode else ""
    out = []
    split = [i for i, s in enumerate(state) if s == "liquid + vapour"]
    if split:
        ph = run["phases"]
        i0 = split[0]
        top = max(split, key=lambda i: ph["vapour_share"][i] or 0.0)
        t, p = points[i0]
        x0 = next(v for v in ph["salinity"] if v is not None)
        out.append(f"Phase separation{where}: by its NaCl-equivalent salinity ({x0:.1f} wt%) the fluid "
                   f"splits into brine and vapour from about {t:.0f} °C and {p:.0f} bar (Driesner and Heinrich 2007). "
                   f"At most {ph['vapour_share'][top]:.0f}% of its mass is vapour with "
                   f"{ph['vapour_salinity'][top]:.2g} wt% NaCl, against {ph['brine_salinity'][top]:.3g} wt% in the brine. "
                   + ("The chemistry shown is that of the whole fluid; the Brine and vapour tab has the split."
                      if follow == "whole" else _follow_note(run, follow)))
    halite = [i for i, s in enumerate(state) if s in ("vapour + halite", "liquid + halite")]
    if halite:
        t, p = points[halite[0]]
        out.append(f"By its salinity the fluid would be saturated with halite{where} from about {t:.0f} °C and "
                   f"{p:.0f} bar (NaCl-H2O alone; the calculation's own halite saturation index is the one to trust).")
    outside = [i for i, s in enumerate(state) if s == "outside"]
    if outside and len(outside) < len(state):
        out.append("Phase separation is checked only from 10 to 490 bar (the range of the NaCl-H2O table); "
                   "part of this path is outside it.")
    elif outside and any(t > 300 for t, _ in points):
        out.append("Phase separation is checked only from 10 to 490 bar (the range of the NaCl-H2O table), so it "
                   "is not checked on this path.")
    return out


def _follow_note(run: dict, follow: str) -> str:
    """The phase-separation note's last sentence when the run follows the brine or the vapour."""
    gone = [v for v in run["phases"].get("split_off_kg", []) if v is not None]
    left = f" By the end {gone[-1]:.2g} kg of fluid has left." if gone and gone[-1] > 0 else ""
    if follow == "brine":
        return ("The chemistry shown is that of the brine: at each step the vapour boils off and leaves, taking "
                "the water and dissolved gases with it." + left + " Brines above about 20 wt% NaCl are "
                "beyond the activity model, so points there may be left blank.")
    return ("The chemistry shown is that of the vapour: at each step the brine stays behind with most of the "
            "salt; dissolved gases go with the water." + left)


def _bands(run: dict, samples: list[dict]) -> dict:
    """{group: {key: [low, high]}}: per point, the BAND_PERCENTILES of the samples, widened to take in
    the run's own value, for every line the run has."""
    out: dict[str, dict] = {}
    if len(samples) < 3:
        return out
    for group, lines in run.items():
        if not isinstance(lines, dict) or group == "bands":
            continue
        fill = 0.0 if group in AMOUNT_GROUPS else None
        here = out.setdefault(group, {})
        for key, line in lines.items():
            cols = [s.get(group, {}).get(key) for s in samples]
            lo, hi = [], []
            for i, v in enumerate(line):
                vals = [c[i] if c is not None else fill for c in cols]
                vals = [x for x in vals if x is not None]
                if v is None or len(vals) < 3:
                    lo.append(None)
                    hi.append(None)
                    continue
                a, b = np.percentile(vals, BAND_PERCENTILES)
                lo.append(_sig(min(float(a), v)))
                hi.append(_sig(max(float(b), v)))
            here[key] = [lo, hi]
    return out


def _catalog(db, runs: dict[str, dict], sc: Scenario) -> dict:
    """Display names for everything that can be plotted."""
    species, elements, minerals, gases = {}, {}, {}, {}
    blocked = {b.lower() for b in sc.blocked_minerals}
    for run in runs.values():
        for k in run["species"]:
            sp = db.species.get(k)
            z = sp.charge if sp is not None else None
            species[k] = {"label": pretty_species(k, z), "charge": z, "mw": _mw(db, k)}
        for k in run["elements"]:
            elements[k] = {"label": k, "mw": db.elements.get(k)}
        for k in run.get("gas", {}):
            gases[k] = {"label": pretty_species(k[:-3], 0).replace("(aq)", "") + " gas",
                        "mw": _mw(db, k)}
        for group in ("minerals", "saturation"):
            for k in run[group]:
                minerals[k] = {"label": pretty_mineral(k), "blocked": k.lower() in blocked, "mw": _mw(db, k)}
    kinetic = {}
    for run in runs.values():
        for k in run.get("kinetic", {}):
            what, name = k.split(":", 1)
            shown = pretty_mineral(name) if name in db.species else name
            kinetic[k] = {"label": f"{shown} rate" if what == "rate" else
                          f"{shown} left, mixed" if what == "mixed" else f"{shown} left",
                          "unit": ("mol/s" if name in db.species else "g/s") if what == "rate" else "% of start"}
    composition = {}
    for run in runs.values():
        for k in run.get("composition", {}):
            ss, member = k.split(":", 1)
            if ss.startswith("rim "):
                composition[k] = {"label": f"{pretty_mineral(member)} in {ss[4:]}, newest zone", "unit": "mole fraction"}
                continue
            composition[k] = {"label": f"{pretty_mineral(member)} in {ss}", "unit": "mole fraction"}
    phases = {"salinity": {"label": "Salinity of the whole fluid", "unit": "wt% NaCl"},
              "vapour_share": {"label": "Vapour share of the fluid", "unit": "% by mass"},
              "brine_salinity": {"label": "Brine salinity", "unit": "wt% NaCl"},
              "vapour_salinity": {"label": "Vapour salinity", "unit": "wt% NaCl"},
              "split_off_kg": {"label": ("Vapour boiled off" if sc.follow_phase == "brine" else "Brine left behind"),
                               "unit": "kg per kg of starting water"}}
    isotope = {}
    words = {"water": "water", "DIC": "dissolved inorganic carbon", "CH4": "dissolved methane",
             "sulfate": "dissolved sulfate", "sulfide": "dissolved sulfide", "fluid": "fluid",
             "H2": "dissolved H₂", "H2O(g)": "steam (water vapour in the gas)", "CO2(g)": "CO₂ gas",
             "CH4(g)": "methane gas", "H2(g)": "H₂ gas", "H2S(g)": "H₂S gas"}
    for run in runs.values():
        for k in run.get("isotopes", {}):
            what, carrier = k.split(":", 1)
            shown = words.get(carrier) or pretty_mineral(carrier)
            if carrier not in words and not shown[1:2].isupper():
                shown = shown[0].lower() + shown[1:]
            if what == "87Sr/86Sr":
                isotope[k] = {"label": "87Sr/86Sr of the fluid", "unit": "ratio"}
            else:
                isotope[k] = {"label": f"δ{what[1:]} {shown}", "unit": f"‰ {isotopes.STANDARDS[what]}"}
    sorbed, partition = {}, {}
    kd_words = {"sediment": "bed sediment", "suspended": "suspended matter", "soil": "soil"}
    for run in runs.values():
        for k in run.get("partition", {}):
            el, where = k.split("|", 1)
            partition[k] = {"label": f"{el} on {kd_words.get(where, where) if where in kd_words else where}"
                            + (" (Kd)" if where in kd_words else ""), "unit": "L/kg"}
        for k in run.get("sorbed", {}):
            if k.endswith(" (Kd)"):
                sorbed[k] = {"label": f"{k[:-5]} held by partition coefficient (Kd)", "unit": "mol"}
                continue
            if k.startswith("Hfo_"):
                site = "strong" if k.startswith("Hfo_s") else "weak"
                sorbed[k] = {"label": f"{k[5:]} on ferric oxide ({site} sites)", "unit": "mol"}
            else:
                ion = re.sub(r"X\d*$", "", k)
                sorbed[k] = {"label": f"{ion} on exchange sites ({k})", "unit": "mol"}
    energy = {}
    first = preset(sc.fluid).label.lower() if sc.fluid in PRESETS else "the starting fluid"
    for r in catabolic.REACTIONS:
        energy[f"dG:{r.key}"] = {"label": f"ΔG {r.label.lower()} ({r.equation})", "unit": "kJ/mol"}
        energy[f"E:{r.key}"] = {"label": f"{r.label} energy", "unit": "J/kg"}
        energy[f"Es:{r.key}"] = {"label": f"{r.label} energy per kg of {first}", "unit": "J/kg"}
    return {"species": species, "elements": elements, "minerals": minerals, "gas": gases,
            "kinetic": kinetic, "energy": energy, "composition": composition, "phases": phases, "isotopes": isotope,
            "sorbed": sorbed, "partition": partition}


def _mw(db, name: str) -> float | None:
    """Formula weight (g/mol) for the mass units of the results window."""
    try:
        return _sig(db.molecular_weight(name))
    except (KeyError, TypeError):
        return None
