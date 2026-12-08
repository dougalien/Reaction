"""Optional aqueous species (data/optional_aq.csv): FeCl4-2 with HKF parameters fitted to Testemale et al. (2009)."""
import pytest

from reaction.app import config
from reaction.app.engine import Engine
from reaction.app.scenario import Scenario
from reaction.equilibrium import System
from reaction.thermo.eosdb import OPTIONAL


@pytest.fixture(scope="module")
def engine():
    if not (config.external_dir() / "OBIGT" / "inorganic_aq.csv").exists():
        pytest.skip("thermodynamic data not found; set REACTION_DATA_DIR")
    return Engine()


def test_fecl4_logk_inside_testemale_ranges(engine):
    """log K of FeCl4-2 = Fe+2 + 4Cl- at 500 bar against Testemale et al. (2009, Chem. Geol. 264, Table 4) and its
    90 % ranges: 200 and 300 C within 0.6 of -1.2 and -4.0; 400 C below -8.1, 450 C below -11.1; 25 C above 2.2,
    100 C above 1.5."""
    sp = engine.db.species["FeCl4-2"]
    assert sp.subtype == OPTIONAL
    assert sp.reaction == {"FeCl4-2": -1.0, "Fe+2": 1.0, "Cl-": 4.0}
    k = {t: sp.logk(t, 500.0) for t in (25.0, 100.0, 200.0, 300.0, 400.0, 450.0)}
    assert abs(k[200.0] + 1.2) <= 0.6 and abs(k[300.0] + 4.0) <= 0.6
    assert k[400.0] < -8.1 and k[450.0] < -11.1
    assert k[25.0] > 2.2 and k[100.0] > 1.5


def test_fecl4_only_when_asked(engine):
    db = engine.db
    basis = ["H2O", "H+", "Fe+2", "Cl-", "Na+"]
    assert "FeCl4-2" not in System(db, basis).net.dep_names
    assert "FeCl4-2" in System(db, basis, optional=("FeCl4-2",)).net.dep_names


def _card(**extra):
    return Scenario(fluid="custom", analysis="Na 1.0\nCl 1.0\nFe 0.001", units="molal", ph=4.0,
                    t_start_c=380.0, t_end_c=400.0, p_start_bar=500.0, p_end_bar=500.0, steps=3,
                    activity_model="bgamma", isotopes=False, minerals_form=False, **extra)


def test_fecl4_card_option(engine):
    """In a hot 1 molal NaCl fluid the complex holds most of the iron; without the option the run is as before."""
    plain = engine.run(_card())["modes"]["static"]["species"]
    with4 = engine.run(_card(fecl4=True))["modes"]["static"]["species"]
    assert "FeCl4-2" not in plain
    fe = sum(v[-1] for k, v in with4.items() if k.startswith("Fe") and "Fe" in k and v[-1])
    assert with4["FeCl4-2"][-1] > 0.5 * 0.001
    assert with4["FeCl2"][-1] < plain["FeCl2"][-1]
    assert fe > 0
