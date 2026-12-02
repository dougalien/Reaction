"""The heating run on the real engine.  Needs the thermodynamic data (see app/config.py)."""
import math

import pytest

from reaction.app import config
from reaction.app.engine import Engine
from reaction.app.narrate import story
from reaction.app.scenario import Scenario, depth_m


@pytest.fixture(scope="module")
def engine():
    if not (config.external_dir() / "OBIGT" / "inorganic_aq.csv").exists():
        pytest.skip("thermodynamic data not found; set REACTION_DATA_DIR")
    return Engine()


@pytest.fixture(scope="module")
def result(engine):
    card = Scenario(t_start_c=25.0, t_end_c=250.0, steps=10, p_start_bar=500.0, p_end_bar=500.0, mode="both")
    return engine.run(card)


def test_both_modes_are_returned_on_the_same_grid(result):
    assert set(result["modes"]) == {"static", "flow_through"}
    assert len(result["x"]["values"]) == 10
    for run in result["modes"].values():
        assert all(v is not None for v in run["properties"]["pH"])
        assert len(run["species"]["Mg+2"]) == 10


def test_anhydrite_appears_on_heating_near_150c(result):
    temps = result["x"]["values"]
    amounts = result["modes"]["static"]["minerals"]["anhydrite"]
    first = next(i for i, v in enumerate(amounts) if v > 1e-6)
    assert 100 <= temps[first] <= 175                 # Bischoff and Seyfried (1978): about 150 C
    sat = result["modes"]["static"]["saturation"]["anhydrite"]
    assert sat[first - 1] < 0 and abs(sat[first]) < 1e-6   # undersaturated before, at saturation after


def test_ph_falls_on_heating_and_blocked_carbonates_stay_out(result):
    ph = result["modes"]["static"]["properties"]["pH"]
    assert ph[0] > 7.5 and ph[-1] < ph[0] - 2
    minerals = result["modes"]["static"]["minerals"]
    assert "dolomite" not in minerals and "magnesite" not in minerals
    assert max(result["modes"]["static"]["saturation"]["dolomite"]) > 0      # supersaturated yet blocked


def test_mass_is_conserved_in_the_static_run(result):
    """Sulfur dissolved plus sulfur in anhydrite equals the sulfur the seawater started with."""
    run = result["modes"]["static"]
    start = result["start_elements"]["S"]
    for i in range(10):
        dissolved = run["elements"]["S"][i] * run["properties"]["water_kg"][i]
        solid = run["minerals"].get("anhydrite", [0.0] * 10)[i] + run["minerals"].get("kieserite", [0.0] * 10)[i]
        assert dissolved + solid == pytest.approx(start, rel=2e-4)


def test_flow_through_keeps_what_static_redissolves(result):
    st, ft = result["modes"]["static"]["minerals"], result["modes"]["flow_through"]["minerals"]
    # calcite forms on warming and static heating redissolves it as the fluid turns acid;
    # in flow-through it was left behind and stays
    assert ft["calcite"][-1] > 0
    assert st.get("calcite", [0.0])[-1] < ft["calcite"][-1]


def test_story_and_catalog_are_consistent(result):
    text = " ".join(story(result))
    assert "anhydrite" in text
    for mode_run in result["modes"].values():
        for name in mode_run["species"]:
            assert name in result["catalog"]["species"]
        for table in ("minerals", "saturation"):
            for name in mode_run[table]:
                assert name in result["catalog"]["minerals"]
    assert math.isfinite(result["elapsed_s"])


def test_a_bad_card_is_refused(engine):
    with pytest.raises(ValueError, match="boils"):
        engine.run(Scenario(p_start_bar=100.0, p_end_bar=100.0))


def test_flow_through_runs_above_the_critical_temperature(engine):
    """Leaving minerals behind must not need a saturation pressure, which does not exist above 374 C."""
    card = Scenario(t_start_c=300.0, t_end_c=450.0, steps=4, p_start_bar=1000.0, p_end_bar=1000.0,
                    mode="flow_through")
    run = engine.run(card)["modes"]["flow_through"]
    assert all(v is not None for v in run["properties"]["pH"])
    assert run["minerals"]["anhydrite"][-1] > 0


def test_a_failed_step_does_not_change_the_flow_through_result(engine, monkeypatch):
    """A step that fails to converge is retried in smaller steps; minerals are left behind where they
    would start to redissolve, not at the steps, so the retry changes nothing."""
    from reaction import path as path_module
    from reaction.speciation import SpeciationError

    card = Scenario(t_start_c=25.0, t_end_c=350.0, steps=8, p_start_bar=500.0, p_end_bar=500.0,
                    mode="flow_through")
    plain = engine.run(card)["modes"]["flow_through"]
    target = card.points()[5][0]
    real, failed = path_module.equilibrate, []

    def flaky(system, t_c, *args, **kwargs):
        if abs(t_c - target) < 1e-9 and not failed:
            failed.append(t_c)
            raise SpeciationError("simulated convergence failure")
        return real(system, t_c, *args, **kwargs)

    monkeypatch.setattr(path_module, "equilibrate", flaky)
    retried = engine.run(card)["modes"]["flow_through"]
    assert failed
    assert set(retried["minerals"]) == set(plain["minerals"])
    for name, amounts in plain["minerals"].items():
        assert retried["minerals"][name] == pytest.approx(amounts, rel=1e-6, abs=1e-12)
    assert retried["properties"]["pH"] == pytest.approx(plain["properties"]["pH"], abs=1e-6)


def test_flow_through_leaves_calcite_behind_where_it_would_redissolve(engine):
    """Calcite forms on warming and redissolves in the static run; in flow-through the amount left
    behind stops growing where the static run starts to lose it, and never falls."""
    card = Scenario(t_start_c=25.0, t_end_c=250.0, steps=10, p_start_bar=500.0, p_end_bar=500.0,
                    mode="flow_through")
    ft = engine.run(card)["modes"]["flow_through"]["minerals"]["calcite"]
    assert all(b >= a * (1 - 1e-9) for a, b in zip(ft, ft[1:]))
    assert ft[-1] > 0


def test_flush_replaces_the_fluid_and_keeps_the_solid(engine):
    """Flush mode (Bethke's flush model): calcite dissolving at measured rates in fresh water.  In the static
    run the water fills with calcium and the calcite slows toward saturation; in flush mode fresh water
    replaces the fluid after each step, so the water at each point holds only that step's calcium and the
    calcite goes on dissolving at the rate of the fresh water."""
    from reaction.app.scenario import example_card
    import dataclasses
    card = example_card("kinetics")
    st = engine.run(dataclasses.replace(card, mode="static"))["modes"]["static"]
    fl = engine.run(dataclasses.replace(card, mode="flush"))["modes"]["flush"]
    left_st, left_fl = st["kinetic"]["left:calcite"], fl["kinetic"]["left:calcite"]
    ca_st, ca_fl = st["elements"]["Ca"], fl["elements"]["Ca"]
    dissolved = [(left_fl[i - 1] - left_fl[i]) / 100.0 for i in range(1, len(left_fl))]
    start = ca_fl[0]
    for i in range(2, len(ca_fl)):          # one step's calcium over the starting water, not the total
        moles = card.reactants[0]["amount"] / 100.087 if card.reactants[0]["unit"] == "g" else None
        assert ca_fl[i] - start == pytest.approx(dissolved[i - 1] * moles, rel=0.05, abs=1e-12)
    assert ca_st[-1] - ca_st[0] > 3 * (ca_fl[-1] - ca_fl[0])
    assert left_fl[-1] < left_st[-1]                               # the fresh water keeps it dissolving
    late = lambda left: left[-2] - left[-1]                        # noqa: E731
    assert late(left_fl) > 3 * late(left_st)


def test_flush_refuses_sorption_and_columns():
    assert any("flush" in p for p in Scenario(mode="flush", exchange_meq=10.0).problems())
    assert not Scenario(mode="flush").problems()
    assert Scenario(mode="flush", flush_fraction=0.0).problems()


def test_burial_follows_the_pore_water(engine):
    """A foram and a pteropod resting below the calcite saturation horizon of the Ceara Rise column and buried
    20 cm.  The pore-water values here are synthetic test inputs, not measurements: with bottom water all the
    way down both shells dissolve in the first step (years, against the kyr of burial); with a pore water of
    higher alkalinity the calcite is saturated and the foram survives while the pteropod still dissolves."""
    from reaction.app.scenario import example_card
    import dataclasses
    card = dataclasses.replace(example_card("ceara"), sinking=False, depth_axis=False, burial=True,
                               p_start_bar=451.0, p_end_bar=451.0, steps=6, sedimentation_cm_kyr=2.0,
                               burial_depth_cm=20.0)
    assert not card.problems() and card.burial_kyr == 10.0
    assert card.burial_cm(card.tp(1.0)[1]) == pytest.approx(20.0)
    assert card.tp(0.0)[0] == card.tp(1.0)[0] == pytest.approx(card.profile_at(depth_m(451.0))[0])
    bare = engine.run(card)
    run = bare["modes"]["flush"]
    assert bare["varies"][:2] == ["burial", "time"] and "temperature_c" not in bare["varies"]
    assert bare["axes"]["burial"]["values"][-1] == 20.0 and bare["axes"]["time"]["unit"] == "kyr"
    assert bare["axes"]["time"]["values"][-1] == 10.0
    assert run["saturation"]["calcite"][0] < 0 and run["minerals"]["calcite"][-1] < 1e-12
    assert any("no pore-water profile" in n for n in bare["notes"])
    pore = engine.run(dataclasses.replace(card, porewater_profile=[[0, 2400, 2250], [20, 2600, 2400]]))
    run = pore["modes"]["flush"]
    assert all(x > 0 for x in run["saturation"]["calcite"])
    assert run["minerals"]["calcite"][-1] * 100.087e6 == pytest.approx(20.0, rel=1e-6)
    assert run["minerals"]["aragonite"][-1] < 1e-12
    assert any("pore-water profile (2 depths, 0 to 20 cm" in n for n in pore["notes"])


def test_burial_in_a_sediment_column(engine):
    """Burial through the pore water of the sediment column (Hales and Emerson 1997, Station A values: 4000 m,
    65% CaCO3, O2 flux 24 umol/cm2/yr, k 125%/day, n 4.5).  The sedimentation rate (2 cm/kyr) is a test
    value, not a Ceara Rise measurement.  Above the saturation horizon, metabolic CO2 still dissolves calcite
    in the top centimetres: the foram loses part of its mass, the pteropod all of it."""
    from reaction.app.scenario import example_card
    import dataclasses
    card = dataclasses.replace(example_card("ceara"), sinking=False, depth_axis=False, burial=True,
                               p_start_bar=406.3, p_end_bar=406.3, steps=11, sedimentation_cm_kyr=2.0,
                               burial_depth_cm=10.0, sediment_column=True, porosity=0.65, caco3_wt_pct=65.0,
                               sediment_k_pct_day=125.0, sediment_n=4.5, o2_flux_umol_cm2_yr=24.0, co2_per_o2=0.64,
                               respiration_depth_cm=0.5)
    assert not card.problems()
    res = engine.run(card)
    run = res["modes"]["flush"]
    cal = [v * 100.087e6 for v in run["minerals"]["calcite"]]
    assert run["saturation"]["calcite"][0] > 0 > run["saturation"]["calcite"][1]   # undersaturated below
    assert 5.0 < cal[-1] < 19.0 and cal[-1] == pytest.approx(cal[-2], rel=0.01)     # loss in the top cm only
    assert run["minerals"]["aragonite"][-1] < 1e-12
    assert any("Hales and Emerson" in n and "umol CaCO3 per cm2" in n for n in res["notes"])
    missing = dataclasses.replace(card, sediment_k_pct_day=None).problems()
    assert any("sediment_k_pct_day" in p for p in missing)
    # without mixing the foram keeps exp(-int lam dz / w) of its mass: about 57% for these values
    assert cal[-1] == pytest.approx(11.5, abs=0.3)
    mixed = engine.run(dataclasses.replace(card, mixed_layer_cm=8.0, biodiffusion_cm2_yr=0.2))
    left = mixed["modes"]["flush"]["kinetic"]["mixed:calcite"]
    assert left[0] == pytest.approx(left[-1], rel=0.05)        # well mixed through the layer
    assert 100.0 * cal[-1] / 20.0 < left[-1] < 70.0            # mixing preserves more (well-mixed limit 64%)
    assert mixed["catalog"]["kinetic"]["mixed:calcite"]["label"].endswith("left, mixed")
    assert dataclasses.replace(card, mixed_layer_cm=8.0).problems()


def test_burial_checks_its_inputs():
    import dataclasses
    rx = [{"name": "forams", "amount": 2e-5, "unit": "g"}]
    ok = Scenario(burial=True, kinetics=True, reactants=rx)
    assert not ok.problems()
    assert any("burial" in p for p in dataclasses.replace(ok, kinetics=False).problems())
    assert dataclasses.replace(ok, sedimentation_cm_kyr=0.0).problems()
    assert dataclasses.replace(ok, porewater_profile=[[0, 2400]]).problems()
    assert dataclasses.replace(ok, porewater_profile=[[5, 2400, 2250], [0, 2600, 2400]]).problems()
    card = dataclasses.replace(ok, porewater_profile=[[0, 2400, 2250], [10, 2600, 2450]])
    assert card.porewater_at(5.0) == pytest.approx((2500e-6, 2350e-6))
    assert card.porewater_at(50.0) == pytest.approx((2600e-6, 2450e-6))


@pytest.mark.parametrize("key", ["rainwater", "vent_fluid", "formation_brine"])
def test_every_preset_fluid_runs(engine, key):
    card = Scenario(fluid=key, t_start_c=25.0, t_end_c=300.0, steps=6, p_start_bar=500.0,
                    p_end_bar=500.0, mode="static")
    res = engine.run(card)
    assert all(v is not None for v in res["modes"]["static"]["properties"]["pH"])
    assert res["fluid"]["key"] == key and res["fluid"]["analysis"]


def test_vent_fluid_precipitates_silica_on_heating(engine):
    res = engine.run(Scenario(fluid="vent_fluid", t_start_c=25.0, t_end_c=300.0, steps=6,
                              p_start_bar=500.0, p_end_bar=500.0, mode="static"))
    assert res["modes"]["static"]["minerals"]["quartz"][0] > 1e-3          # 17 mmol/kg silica
    assert any("Charge balance closed on Cl" in n for n in res["notes"])


def test_charge_balance_closes_on_the_chosen_ion(engine):
    card = Scenario(fluid="custom", analysis="Na 100 mmol/kg\nCl 80 mmol/kg\nCa 5 mmol/kg", ph=7.0)
    sp, notes = engine.starting_fluid(card)
    assert abs(sp.charge_imbalance) < 1e-10
    assert sp.totals["Cl-"] > 0.08 / (1 - 6.4e-3) and any("Cl⁻" in n for n in notes)
    card.charge_balance = "Na+"
    sp, notes = engine.starting_fluid(card)
    assert abs(sp.charge_imbalance) < 1e-10 and sp.totals["Na+"] < 0.1
    card.charge_balance = "none"
    sp, notes = engine.starting_fluid(card)
    assert sp.charge_imbalance > 0.01 and any("out of charge balance" in n for n in notes)


def test_reacting_albite_makes_clay_and_quartz_and_a_water_rock_axis(engine):
    card = Scenario(t_start_c=25.0, t_end_c=25.0, p_start_bar=1.0, p_end_bar=1.0, steps=6, mode="static",
                    reactants=[{"name": "Albite", "amount": 10.0, "unit": "g"}])
    res = engine.run(card)
    assert res["varies"][:2] == ["reacted", "water_rock"] and res["x"]["key"] == "reacted"
    assert res["axes"]["reacted"]["values"][-1] == pytest.approx(10.0)
    assert res["axes"]["water_rock"]["values"][0] is None and res["axes"]["water_rock"]["values"][-1] == 100.0
    run = res["modes"]["static"]
    assert all(v is not None for v in run["properties"]["pH"])
    assert run["minerals"]["quartz"][-1] > 0.01
    # all the sodium of 10 g of albite stays in solution
    na_added = 10.0 / 262.22
    na = [run["elements"]["Na"][i] * run["properties"]["water_kg"][i] for i in (0, -1)]
    assert na[1] - na[0] == pytest.approx(na_added, rel=2e-3)


def test_titration_axis_is_in_millimoles(engine):
    card = Scenario(t_start_c=25.0, t_end_c=25.0, p_start_bar=1.0, p_end_bar=1.0, steps=6, mode="static",
                    reactants=[{"name": "HCl", "amount": 0.02, "unit": "mol"}])
    res = engine.run(card)
    assert res["varies"] == ["reacted"] and res["axes"]["reacted"]["unit"] == "mmol per kg water"
    ph = res["modes"]["static"]["properties"]["pH"]
    assert ph[-1] < 2.5 < ph[0]


def test_unknown_or_redox_reactants_are_refused_clearly(engine):
    base = dict(t_start_c=25.0, t_end_c=25.0, p_start_bar=1.0, p_end_bar=1.0, steps=4)
    with pytest.raises(ValueError, match="not a mineral"):
        engine.run(Scenario(**base, reactants=[{"name": "unobtainium", "amount": 1.0, "unit": "g"}]))
    brine, _ = Scenario(**base, fluid="formation_brine").changed({"redox": "none"})
    with pytest.raises(ValueError, match="redox state"):        # redox switched off on purpose
        engine.run(brine.changed({"reactants": [{"name": "magnetite", "amount": 1.0, "unit": "g"}]})[0])


def test_solved_state_carries_the_water_activity_it_was_solved_with(engine):
    """The active set ranks minerals by saturation computed from the returned activities; with a stale
    water activity, two polymorphs of a hydrous-reaction mineral (K-feldspar, microcline) each looked
    supersaturated when the other was present, and the search cycled."""
    from reaction.constants import LN10
    from reaction.equilibrium import System, equilibrate
    sp, _ = engine.starting_fluid(Scenario())
    basis = [b for b in sp.basis_names if b not in ("H2O", "H+")]
    state = equilibrate(System(engine.db, basis), 25.0, dict(sp.component_totals), pressure_bar=1.0)
    assert state._u[0] == pytest.approx(state.speciation.log_a_water * LN10, abs=1e-12)
    assert state.speciation.log_a_water < -0.005


def test_mixing_vent_fluid_with_cold_seawater(engine):
    card = Scenario(fluid="vent_fluid", t_start_c=350.0, p_start_bar=250.0, p_end_bar=250.0, steps=11,
                    mode="both", mix_with="seawater", mix_ratio=10.0, mix_t_c=2.0)
    res = engine.run(card)
    assert res["varies"] == ["mixed", "mix_fraction", "temperature_c"]
    temps = res["axes"]["temperature_c"]["values"]
    assert temps[0] == 350.0 and temps[-1] == pytest.approx((350.0 + 10 * 2.0) / 11, rel=1e-5)
    assert res["axes"]["mix_fraction"]["values"][-1] == pytest.approx(10 / 11, rel=1e-5)
    st, ft = res["modes"]["static"], res["modes"]["flow_through"]
    # chloride is in no mineral: what is dissolved at the end is the vent fluid's plus ten seawaters'
    vent, _ = engine.starting_fluid(Scenario(fluid="vent_fluid"))
    sea, _ = engine.starting_fluid(Scenario(fluid="seawater"))
    cl_end = st["elements"]["Cl"][-1] * st["properties"]["water_kg"][-1]
    assert cl_end == pytest.approx(vent.totals["Cl-"] + 10 * sea.totals["Cl-"], rel=1e-4)
    # anhydrite forms where hot vent fluid meets seawater sulfate; cooling redissolves it unless it
    # was left behind
    assert max(v for v in st["minerals"]["anhydrite"] if v is not None) > 1e-3
    assert st["minerals"]["anhydrite"][-1] < 1e-9 < ft["minerals"]["anhydrite"][-1]


def test_mixing_without_its_own_temperature_follows_the_path(engine):
    card = Scenario(t_start_c=25.0, t_end_c=25.0, p_start_bar=1.0, p_end_bar=1.0, steps=5,
                    mix_with="rainwater", mix_ratio=4.0)
    res = engine.run(card)
    assert res["varies"] == ["mixed", "mix_fraction"]
    assert set(res["axes"]["temperature_c"]["values"]) == {25.0}
    na = res["modes"]["static"]["species"]["Na+"]
    assert na[-1] < na[0] / 4


def test_redox_of_the_starting_fluids(engine):
    sea, notes = engine.starting_fluid(Scenario(fluid="seawater"))
    assert sea.log_fo2 == pytest.approx(-0.678, abs=1e-3) and any("air" in n for n in notes)
    vent, _ = engine.starting_fluid(Scenario(fluid="vent_fluid"))
    assert vent.species["H2"].molality == pytest.approx(0.5e-3 / (1 - 0.031), rel=0.02)   # the couple
    sulfide = vent.species["H2S"].molality + vent.species["HS-"].molality
    assert sulfide == pytest.approx(vent.totals["SO4-2"], rel=1e-3)      # all sulfur reduced
    card = Scenario(fluid="custom", analysis="Na 10\nCl 10\nFe 1\nFe3+ 0.2", units="mmol/kg", ph=2.0,
                    charge_balance="Cl-")
    fe, _ = engine.starting_fluid(card)
    assert fe.species["Fe+3"].molality > 0 and fe.totals["Fe+2"] == pytest.approx(1.2e-3, rel=1e-3)


def test_a_reduced_fluid_heats_without_failed_steps(engine):
    """The redox budget of a reduced fluid is negative; log fO2 moves by tens of units with
    temperature and the solver must follow it."""
    card = Scenario(fluid="vent_fluid", t_start_c=25.0, t_end_c=350.0, steps=12, p_start_bar=500.0,
                    p_end_bar=500.0)
    res = engine.run(card)
    assert not any("No equilibrium" in n for n in res["notes"])
    st = res["modes"]["static"]
    assert st["minerals"]["pyrite"][0] > 1e-4                     # iron sulfide at 25 C
    fo2 = st["properties"]["log_fO2"]
    assert fo2[0] < -60 and fo2[-1] > fo2[0] and "log_fO2" in res["modes"]["static"]["properties"]


def test_without_redox_there_is_no_fo2_to_plot(engine):
    card, _ = Scenario(fluid="formation_brine", t_start_c=25.0, t_end_c=100.0, steps=3).changed({"redox": "none"})
    assert "log_fO2" not in engine.run(card)["modes"]["static"]["properties"]


def test_every_fluid_carries_redox_and_the_story_tells_it(engine):
    from reaction.app.narrate import story
    card = Scenario(fluid="custom", analysis="Na 100\nCl 154\nCa 10\nHCO3 60", ph=7.0, t_start_c=25.0,
                    t_end_c=100.0, steps=3, mode="static")
    res = engine.run(card)
    assert "log_fO2" in res["modes"]["static"]["properties"]
    assert any("assumed" in n for n in res["notes"])
    assert "Eh goes from" in story(res)[0]


def test_crystalline_basalt_brings_its_oxides_sulfide_and_apatite(engine):
    from reaction.app import rocks
    names = [r["name"] for r in rocks.mineral_reactants(rocks.MINERAL_ROCKS["crystalline_basalt"], 10.0)]
    assert {"magnetite", "pyrrhotite", "hydroxyapatite"} <= set(names)
    card = Scenario(fluid="formation_brine", t_start_c=25.0, t_end_c=150.0, steps=3, mode="static",
                    reactants=[{"name": n, "amount": a["amount"], "unit": "g"} for n, a in
                               zip(names, rocks.mineral_reactants(rocks.MINERAL_ROCKS["crystalline_basalt"], 10.0))])
    res = engine.run(card)
    assert all(v is not None for v in res["modes"]["static"]["properties"]["pH"])


def test_iron_oxides_react_once_the_redox_state_is_tracked(engine):
    card = Scenario(t_start_c=25.0, t_end_c=25.0, p_start_bar=1.0, p_end_bar=1.0, steps=4,
                    reactants=[{"name": "magnetite", "amount": 0.1, "unit": "g"}])
    res = engine.run(card)
    assert "hematite" in res["modes"]["static"]["minerals"] or "goethite" in res["modes"]["static"]["minerals"]


def test_basalt_glass_components_balance_charge_and_redox(engine):
    from reaction.app import rocks
    from reaction.equilibrium import System
    sp, _ = engine.starting_fluid(Scenario())
    basis = list(sp.basis_names) + ["SiO2", "Al+3", "Fe+2", "Mn+2", "HPO4-2"]
    system = System(engine.db, [b for b in basis if b not in ("H2O", "H+")])
    comp, notes = rocks.components_per_gram(rocks.ROCKS["basalt_glass"], engine.db, system.basis)
    charge = sum(engine.db.species[k].charge * v for k, v in comp.items())
    assert charge == pytest.approx(0.0, abs=1e-12)                 # a neutral solid
    assert comp["O2(g)"] == pytest.approx(0.25 * 0.10 * comp["Fe+2"], rel=1e-9)   # its ferric iron
    assert any("Ti" in n for n in notes)
    no_redox = [b for b in system.basis if b != "O2(g)"]
    comp2, notes2 = rocks.components_per_gram(rocks.ROCKS["basalt_glass"], engine.db, no_redox)
    assert "O2(g)" not in comp2 and any("Fe(II)" in n for n in notes2)


def test_seawater_altering_basalt_glass_at_350_c(engine):
    """The greenschist assemblage of hydrothermally altered ocean crust, static and flow-through,
    down to a water/rock ratio of 1."""
    card = Scenario(fluid="seawater", t_start_c=350.0, t_end_c=350.0, p_start_bar=500.0, p_end_bar=500.0,
                    steps=11, mode="both", reactants=[{"name": "basalt glass", "amount": 1000.0, "unit": "g"}])
    res = engine.run(card)
    assert not any("No equilibrium" in n for n in res["notes"])
    assert res["axes"]["water_rock"]["values"][-1] == pytest.approx(1.0)
    for mode in ("static", "flow_through"):
        end = {k: v[-1] for k, v in res["modes"][mode]["minerals"].items()}
        for names in (("albite",), ("clinochlore", "chlorite"), ("epidote", "epidote-clinozoisite"),
                      ("tremolite", "actinolite")):            # pure, or the solid solution (the default)
            assert max(end.get(m, 0.0) for m in names) > 0.01, (mode, names)
    fo2 = res["modes"]["static"]["properties"]["log_fO2"]
    assert fo2[0] > -2 and fo2[-1] < -30                       # the rock reduces the seawater
    st = res["modes"]["static"]["minerals"]
    assert st["anhydrite"][0] > 0.005 and st["anhydrite"][-1] < 1e-9   # anhydrite gives way


def test_sulfate_apart_keeps_sulfate_while_olivine_iron_makes_h2(engine):
    # seawater reacting with Fo90 at 250 C: at equilibrium H2 reduces the sulfate to sulfide; with sulfate held
    # apart the sulfate stays, no sulfide mineral forms, and the H2 that magnetite formation makes stays dissolved
    card = Scenario(fluid="deep_seawater", t_start_c=250.0, t_end_c=250.0, p_start_bar=500.0, p_end_bar=500.0,
                    steps=5, reactants=[{"name": "olivine fo90", "amount": 200.0, "unit": "g"}])
    runs = {apart: engine.run(card.changed({"sulfate_apart": apart})[0])["modes"]["static"] for apart in (False, True)}
    so4 = {a: runs[a]["species"]["SO4-2"][-1] for a in runs}
    assert so4[True] > 10 * so4[False] and so4[True] > 1e-3
    assert runs[False]["minerals"]["pyrite"][-1] > 1e-3          # the sulfate went to pyrite at equilibrium
    for sulfide in ("pyrrhotite", "pyrite"):
        assert max(v or 0.0 for v in runs[True]["minerals"].get(sulfide, [0.0])) < 1e-12
    assert runs[True]["minerals"]["magnetite"][-1] > 1e-2
    assert runs[True]["species"]["H2"][-1] > 100 * runs[False]["species"]["H2"][-1]
