"""Magnetite as a kinetic product (card option kinetic_magnetite): it grows from a seed at the deposition rate of
Oancherd et al. (2025); with no rate it is as if blocked, with a very fast rate it reaches the equilibrium amount."""
import pytest

from reaction import kinetics
from reaction.app import config
from reaction.app import engine as engine_mod
from reaction.app.engine import Engine, KINETIC_MAGNETITE_BLOCKS
from reaction.app.scenario import Scenario, DEFAULT_BLOCKED


@pytest.fixture(scope="module")
def engine():
    if not (config.external_dir() / "OBIGT" / "inorganic_aq.csv").exists():
        pytest.skip("thermodynamic data not found; set REACTION_DATA_DIR")
    return Engine()


def _card(**extra):
    base = dict(fluid="custom", analysis="Na 0.0001\nCl 0.0001\nH2 0.000001", units="molal", ph=7.0, redox="auto",
                t_start_c=300.0, t_end_c=300.0, p_start_bar=500.0, p_end_bar=500.0, steps=4, activity_model="bgamma",
                solid_solutions=True, isotopes=False, kinetics=True, duration=60.0, duration_unit="days",
                surface_area_cm2_per_g=413.0, olivine_avrami=True,
                reactants=[{"name": "olivine fo91", "amount": 2500.0, "unit": "g"}])
    base.update(extra)
    base["blocked_minerals"] = DEFAULT_BLOCKED + ["antigorite", "Mg-cronstedtite"] + base.get("blocked_minerals", [])
    return Scenario(**base)


def _last(run):
    return {k: v[-1] for k, v in run["minerals"].items() if v[-1]}


def test_deposition_law_sign():
    law = kinetics.DepositionLaw()
    assert law.kp(297.0) == pytest.approx(0.0005)
    assert kinetics.DepositionLaw(e_kj=50.0).kp(250.0) < 0.0005


def test_zero_rate_is_blocked(engine, monkeypatch):
    monkeypatch.setattr(engine_mod, "magnetite_deposition", lambda e, s=0.0: kinetics.DepositionLaw(kp_cm_s=0.0))
    kin = engine.run(_card(kinetic_magnetite=True))["modes"]["static"]
    held = engine.run(_card(blocked_minerals=["magnetite", *KINETIC_MAGNETITE_BLOCKS]))["modes"]["static"]
    a, b = _last(kin), _last(held)
    seed = 0.001 / engine.db.molecular_weight("magnetite")
    assert a.pop("magnetite") == pytest.approx(seed, rel=1e-5)
    assert a.keys() == b.keys()
    for k in a:
        assert a[k] == pytest.approx(b[k], rel=1e-5)


def test_fast_rate_reaches_equilibrium(engine, monkeypatch):
    monkeypatch.setattr(engine_mod, "magnetite_deposition", lambda e, s=0.0: kinetics.DepositionLaw(kp_cm_s=1e2))
    kin = engine.run(_card(kinetic_magnetite=True, magnetite_seed_g=1.0))["modes"]["static"]
    eq = engine.run(_card(blocked_minerals=list(KINETIC_MAGNETITE_BLOCKS)))["modes"]["static"]
    seed = 1.0 / engine.db.molecular_weight("magnetite")
    grown = _last(kin)["magnetite"] - seed
    assert grown == pytest.approx(_last(eq)["magnetite"], rel=2e-2)
    assert kin["species"]["H2"][-1] == pytest.approx(eq["species"]["H2"][-1], rel=2e-2)


def test_nucleation_rate_shape(engine):
    from types import SimpleNamespace
    s = SimpleNamespace(temperature_c=300.0, pressure_bar=500.0, totals={"Fe+2": 1e-6})
    law = kinetics.DepositionLaw(sigma_j_m2=0.3)
    assert law.nucleation_rate(s, 1.0, -0.5) == (0.0, 0.0)
    j1, v1 = law.nucleation_rate(s, 1.0, 2.0)
    j2, v2 = law.nucleation_rate(s, 1.0, 4.0)
    assert 0.0 < j1 < j2 and v2 < v1                   # more supersaturated: faster, smaller nuclei
    assert kinetics.DepositionLaw(sigma_j_m2=0.6).nucleation_rate(s, 1.0, 4.0)[0] < j2


def test_high_interfacial_energy_is_seed_only(engine):
    plain = engine.run(_card(kinetic_magnetite=True))["modes"]["static"]
    stiff = engine.run(_card(kinetic_magnetite=True, magnetite_sigma_mj=5000.0))["modes"]["static"]
    assert _last(stiff)["magnetite"] == pytest.approx(_last(plain)["magnetite"], rel=1e-4)
