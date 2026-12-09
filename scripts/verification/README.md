# Verification scripts

These scripts print the numbers in Sections 9 and 10 of the model description
("Reaction©, a geochemical reaction-path code: model description and verification, version 0.1.0").
The test suite runs the same comparisons as pass/fail tests (`tests/test_eq36_cases.py`,
`tests/test_eq6_cases.py`, `tests/test_eosdb_vs_eq36.py`, `tests/test_pressure.py`). These scripts print the
counts and largest differences that the document quotes.

| Script | Document | Needs |
|---|---|---|
| `kw_vs_iapws.py` | Sec. 9, Table 1 | bundled data only |
| `eq3nr_library.py` | Sec. 10.1 | `REACTION_EQ36_DIR`, `REACTION_EQ36_TESTS` |
| `logk_vs_data0.py` | Sec. 10.2 | `REACTION_EQ36_DIR` |

The EQ3/6 v8.0a database and test library are not redistributed. Get them from github.com/LLNL/EQ3_6
("EQ3_6v80a Windows PC.zip", "EQ3_6v8.0a TestLibrary PC.zip"), unpack them, and point the variables at the
`Eq3_6v8.0a` folder and at the test-library folder (the one that contains `3tlib_cmp/`). Run from the
repository root, for example `python scripts/verification/eq3nr_library.py`.
