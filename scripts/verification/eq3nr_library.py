"""Reaction against the stored outputs of the EQ3/6 v8.0a speciation library 3tlib_cmp
(model description, Section 10.1).

Runs every .3i input with data0.cmp and prints the number of input files and problems, the largest
difference, and the counts summed over all problems: species entries (each compared for log molality
and log activity coefficient), mineral saturation indices, and compared values in all.
Run:  python scripts/verification/eq3nr_library.py   (needs REACTION_EQ36_DIR, REACTION_EQ36_TESTS)
"""
from _paths import data0_cmp, eq3_library
from reaction.database import load_data0
from reaction.validation.eq3nr_run import run_case

db = load_data0(data0_cmp())
n_inputs = n_problems = n_species = n_solids = n_values = 0
worst = 0.0
for path in sorted(eq3_library().glob("*.3i")):
    n_inputs += 1
    for rep in run_case(db, path):
        n_problems += 1
        worst = max(worst, rep.max_delta)
        n_species += rep.n_species
        n_solids += rep.n_solids
        n_values += len(rep.deviations)
print("inputs", n_inputs, "problems", n_problems, "max_delta", worst)
print("species", n_species, "solids", n_solids, "values", n_values)
