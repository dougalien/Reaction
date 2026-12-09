"""log Kw of Reaction against IAPWS R11-24 at 500 bar (model description, Section 9 and Table 1).

Prints, for each temperature, the water ionization check of thermo/validity.py: the deviation, the
water density and the rating.  The deviation is IAPWS minus Reaction; Table 1 gives Reaction minus IAPWS.
Run:  python scripts/verification/kw_vs_iapws.py
"""
from reaction.app import config
from reaction.thermo.eosdb import load_eos_database
from reaction.thermo.validity import water_ionization_check

PRESSURE_BAR = 500.0
TEMPERATURES_C = (25, 200, 300, 350, 366, 380, 390, 396, 400, 410, 425, 450)

db = load_eos_database(config.external_dir() / "OBIGT", "current", eq36_database="table")
for t in TEMPERATURES_C:
    print(t, water_ionization_check(db, t, PRESSURE_BAR))
