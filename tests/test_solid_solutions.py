"""Ideal solid solutions: a(endmember) = x^sites, formed in place of the pure endmembers."""
import math

import pytest

from reaction.app import config
from reaction.app.assistant import interpret_rules
from reaction.app.engine import Engine
from reaction.app.narrate import story
from reaction.app.scenario import Scenario
from reaction.equilibrium import System, equilibrate
from reaction.solidsolution import by_name, table


@pytest.fixture(scope="module")
def engine():
    if not (config.external_dir() / "OBIGT" / "inorganic_aq.csv").exists():
        pytest.skip("thermodynamic data not found; set REACTION_DATA_DIR")
    return Engine()


def test_table():
    names = {s.name for s in table()}
    assert {"plagioclase", "carbonate", "chlorite", "olivine"} <= names
    assert by_name()["chlorite"].sites == 5 and by_name()["garnet"].endmembers == ("grossular", "andradite")


def test_endmembers_exist(engine):
    missing = [e for s in table() for e in s.endmembers if e not in engine.db.species]
    assert not missing


def test_mass_action_and_mass_balance(engine):
    """Ca-Mn carbonate from a supersaturated fluid: SI of each endmember = sites * log x, and
    the elements add up."""
    system = System(engine.db, ["Na+", "Cl-", "Ca+2", "Mn+2", "HCO3-"], solid_solutions=[by_name()["carbonate"]])
    bulk = {"H2O": 55.508, "H+": 0.0, "Na+": 0.1, "Cl-": 0.122, "Ca+2": 0.01, "Mn+2": 0.001, "HCO3-": 0.02}
    st = equilibrate(system, 25.0, bulk)
    assert not st.minerals and set(st.solid_solutions) == {"carbonate"}
    members = st.solid_solutions["carbonate"]
    total = sum(members.values())
    for name, moles in members.items():
        assert st.speciation.saturation[name] == pytest.approx(math.log10(moles / total), abs=1e-6)
    mn_left = st.water_kg * st.speciation.component_totals["Mn+2"]
    assert mn_left + members["rhodochrosite"] == pytest.approx(0.001, rel=1e-6)
    assert members["rhodochrosite"] / total > 0.1          # Mn goes into calcite strongly
    assert st.solids["carbonate"] == pytest.approx(total)


def test_without_the_switch_minerals_stay_pure(engine):
    system = System(engine.db, ["Na+", "Cl-", "Ca+2", "Mn+2", "HCO3-"])
    bulk = {"H2O": 55.508, "H+": 0.0, "Na+": 0.1, "Cl-": 0.122, "Ca+2": 0.01, "Mn+2": 0.001, "HCO3-": 0.02}
    st = equilibrate(system, 25.0, bulk)
    assert not st.solid_solutions and st.minerals


def test_greenschist_assemblage(engine):
    card, problems = Scenario().changed({"t_start_c": 350, "t_end_c": 350, "p_start_bar": 500, "p_end_bar": 500,
                                         "steps": 8, "reactants": "500 g basalt", "solid_solutions": True})
    assert not problems and "with solid solutions" in card.describe()
    result = engine.run(card)
    run = result["modes"]["static"]
    end = {k: v[-1] for k, v in run["minerals"].items() if v[-1]}
    assert {"chlorite", "epidote-clinozoisite", "actinolite", "albite"} <= set(end)
    assert not {"clinochlore", "epidote", "tremolite"} & set(end)          # taken over by the mixtures
    x = run["composition"]["chlorite:daphnite"][-1]
    assert 0.05 < x < 0.95
    text = " ".join(story(result))
    assert "clinochlore" in text and "% at the end" in text
    assert any("mix ideally" in n for n in result["notes"])


def test_flow_through_keeps_mass(engine):
    card = Scenario().changed({"t_start_c": 350, "t_end_c": 350, "p_start_bar": 500, "p_end_bar": 500,
                               "steps": 5, "reactants": "200 g basalt", "solid_solutions": True,
                               "mode": "flow_through"})[0]
    run = engine.run(card)["modes"]["flow_through"]
    chlorite = [v or 0.0 for v in run["minerals"].get("chlorite", [])]
    assert chlorite and chlorite[-1] > 0 and all(b >= a * (1 - 1e-6) for a, b in zip(chlorite, chlorite[1:]))


def _olivine_card(**extra):
    """Fo91 in near-pure water at 300 C and 500 bar, 2.5 kg per kg water (Malvoisin et al. 2012 capsules)."""
    return Scenario(fluid="custom", analysis="Na 0.0001\nCl 0.0001\nH2 0.000001", units="molal", ph=7.0,
                    t_start_c=300.0, t_end_c=300.0, p_start_bar=500.0, p_end_bar=500.0, steps=6,
                    activity_model="bgamma", solid_solutions=True, isotopes=False,
                    reactants=[{"name": "olivine fo91", "amount": 2500.0, "unit": "g"}], **extra)


def test_zoned_solids_keep_mass_and_zones(engine):
    """Zoned: earlier solids stop reacting, so the iron adds up, the mean composition differs from the newest
    zone, and more iron ends in magnetite than when every zone re-equilibrates with the H2-rich fluid."""
    fe = 2500.0 / (0.91 * engine.db.molecular_weight("forsterite") + 0.09 * engine.db.molecular_weight("fayalite")) * 0.18
    static = engine.run(_olivine_card())["modes"]["static"]
    zoned = engine.run(_olivine_card(zoned_solids=True))["modes"]["static"]
    for run in (static, zoned):
        mag, bru, srp = (run["minerals"][k][-1] for k in ("magnetite", "ferroan brucite", "serpentine"))
        held = (3 * mag + bru * run["composition"]["ferroan brucite:ferrous hydroxide"][-1]
                + 3 * srp * run["composition"]["serpentine:greenalite"][-1])
        assert held == pytest.approx(fe, rel=1e-3)
    assert "rim serpentine:greenalite" in zoned["composition"] and "rim serpentine:greenalite" not in static["composition"]
    assert zoned["composition"]["rim serpentine:greenalite"][-1] > zoned["composition"]["serpentine:greenalite"][-1]
    assert zoned["minerals"]["magnetite"][-1] > 1.2 * static["minerals"]["magnetite"][-1]
    # the first step has nothing earlier to set aside: both agree there
    assert zoned["minerals"]["magnetite"][1] == pytest.approx(static["minerals"]["magnetite"][1], rel=1e-6)


def test_chat():
    ch = interpret_rules("react seawater with basalt at 350 C with solid solutions", Scenario()).scenario_changes
    assert ch["solid_solutions"] is True
    assert interpret_rules("no solid solutions", Scenario()).scenario_changes["solid_solutions"] is False


def test_site_model_activities():
    """Two-site serpentine: each pure endmember has activity 1; a little Mg-cronstedtite in chrysotile goes as
    x^2 (one Fe3+ on each kind of site), hisingerite as x^3 (two Fe3+ and a vacancy)."""
    import numpy as np
    from reaction.equilibrium import _SiteMix
    from reaction.solidsolution import table as sst
    ss = next(s for s in sst(fe3_serpentine=True) if s.name == "serpentine")
    assert ss.endmembers == ("chrysotile", "greenalite", "Mg-cronstedtite", "hisingerite")
    mx = _SiteMix.__new__(_SiteMix)

    class _M:                                    # just what the constructor reads
        ph_names = list(ss.endmembers)
        nu_ph = np.eye(4)
        logk_ph = np.zeros(4)
    _SiteMix.__init__(mx, _M(), ss, [0, 1, 2, 3])
    assert list(mx.n) == [3, 3, 2, 3]
    for i in range(4):
        assert mx.ln_activity(np.eye(4)[i])[i] == pytest.approx(0.0, abs=1e-12)
    for i, k in ((2, 2), (3, 3)):
        lo, hi = (mx.ln_activity(np.array([1 - x if j == 0 else (x if j == i else 0.0) for j in range(4)]))[i]
                  for x in (1e-6, 1e-5))
        assert (hi - lo) / math.log(10.0) == pytest.approx(k, abs=1e-3)


def _fe3_card(**extra):
    return Scenario(fluid="custom", analysis="Na 0.485\nCl 0.485\nH2 0.000001", units="molal", ph=7.0,
                    t_start_c=230.0, t_end_c=230.0, p_start_bar=350.0, p_end_bar=350.0, steps=4,
                    activity_model="bgamma", solid_solutions=True, isotopes=False,
                    reactants=[{"name": "olivine fo62", "amount": 175.0, "unit": "g"}], **extra)


def test_fe3_serpentine_budget(engine):
    """With Fe(III) in serpentine the iron adds up and the H2 made equals half the Fe(III) formed; holding the
    Fe(III) endmembers back gives the chrysotile-greenalite result."""
    run = engine.run(_fe3_card(serpentine_fe3=True))["modes"]["static"]
    c, mn = ({k: v[-1] for k, v in run[key].items() if v[-1]} for key in ("composition", "minerals"))
    srp = mn["serpentine"]
    assert all(run["minerals"]["serpentine"][1:]) and not any(run["minerals"].get("fayalite", [])[1:])
    cro, his, gre = (c.get(f"serpentine:{k}", 0.0) for k in ("Mg-cronstedtite", "hisingerite", "greenalite"))
    fe3 = 2 * mn.get("magnetite", 0.0) + 2 * srp * (cro + his)
    fe = 3 * mn.get("magnetite", 0.0) + srp * (3 * gre + 2 * cro + 2 * his) + \
        mn.get("ferroan brucite", 0.0) * c.get("ferroan brucite:ferrous hydroxide", 0.0)
    m_ol = 0.62 * engine.db.molecular_weight("forsterite") + 0.38 * engine.db.molecular_weight("fayalite")
    assert fe == pytest.approx(175.0 / m_ol * 0.76, rel=1e-3)
    assert cro > 1e-3
    assert run["species"]["H2"][-1] * run["properties"]["water_kg"][-1] == pytest.approx(fe3 / 2, rel=2e-3)
    plain = engine.run(_fe3_card())["modes"]["static"]
    held = engine.run(_fe3_card(serpentine_fe3=True, blocked_minerals=["Mg-cronstedtite", "hisingerite"]))["modes"]["static"]
    assert held["minerals"]["magnetite"][-1] == pytest.approx(plain["minerals"]["magnetite"][-1], rel=1e-6)
    assert held["composition"]["serpentine:greenalite"][-1] == pytest.approx(
        plain["composition"]["serpentine:greenalite"][-1], rel=1e-6)
