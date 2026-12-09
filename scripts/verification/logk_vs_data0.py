"""log K from the equations of state ("supcrt92" preset) against the SUPCRT92-based grid of data0.cmp,
0-300 C (model description, Section 10.2).

Prints the largest difference for each of the major minerals and aqueous species listed in
tests/test_eosdb_vs_eq36.py, then the number of species compared in all and how many agree within 0.01.
Run:  python scripts/verification/logk_vs_data0.py   (needs REACTION_EQ36_DIR)
"""
import sys
from pathlib import Path

from _paths import data0_cmp
from reaction.app import config
from reaction.database import load_data0
from reaction.thermo.eosdb import load_eos_database
from reaction.validation.logk_compare import compare_logk

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
from test_eosdb_vs_eq36 import MAJOR_PHASES_AND_SPECIES  # noqa: E402

d0 = load_data0(data0_cmp())
db = load_eos_database(config.external_dir() / "OBIGT", "supcrt92", eq36_database=d0)
for row in sorted(compare_logk(d0, db, MAJOR_PHASES_AND_SPECIES), key=lambda r: -r.max_abs):
    print(f"{row.name:12s} {row.max_abs:.4f}")
rows = compare_logk(d0, db)
print("all", len(rows), "within 0.01", sum(r.max_abs < 0.01 for r in rows))
