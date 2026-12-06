"""ceara_surface.py rerun with the buried test's rate factor (shell_k_factor) fitted on 2026-12-06 (default 0.1).

The factor 0.1 is the best fit (RMS 1.5 points) to the mass target built from Johnstone et al. (2010) at five
core-top depths (scripts/ceara_levers.py report, 2026-12-06).  Writes the same CSV columns as ceara_surface.py:
the ten sites and the central regional trend at 1.2, 1.85 and 2.5 cm/kyr, the O2-flux family at 1.85 cm/kyr,
and the 14 Cullen & Curry core tops (trend at the likely rates, +-1 SD O2 at 1.85).

    python scripts/ceara_surface_factor.py out.csv [factor]      (about 50 minutes on 4 cores; resumes)
"""
import csv, dataclasses, sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from ceara_bracket import boudreau_db, kept_pct, pressure_bar
from ceara_surface import (STATIONS, TREND_M, FAMILY_O2, FAMILY_M, LIKELY_CM_KYR, HEADER, trend_site,
                           family_site, coretop_cases)

FACTOR = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1

def run(case):
    from reaction.app.engine import Engine
    from reaction.app.scenario import example_card
    (name, z, caco3, o2), w, f = case
    p = pressure_bar(z)
    card = dataclasses.replace(
        example_card("ceara"), sinking=False, depth_axis=False, burial=True, p_start_bar=p, p_end_bar=p, steps=21,
        sedimentation_cm_kyr=w, burial_depth_cm=20.0, sediment_column=True, porosity=0.65, caco3_wt_pct=caco3,
        sediment_k_pct_day=125.0, sediment_n=4.5, o2_flux_umol_cm2_yr=o2, co2_per_o2=0.64, respiration_depth_cm=0.5,
        mixed_layer_cm=10.0, biodiffusion_cm2_yr=boudreau_db(w), shell_k_factor=f)
    res = Engine().run(card)
    return name, z, caco3, o2, w, kept_pct(res, "calcite"), kept_pct(res, "aragonite")

if __name__ == "__main__":
    out = sys.argv[1]
    cases = [(s, w) for s in list(STATIONS) + [trend_site(z) for z in TREND_M] for w in LIKELY_CM_KYR]
    cases += coretop_cases()
    cases += [(family_site(z, o2), 1.85) for o2 in FAMILY_O2 for z in FAMILY_M]
    seen = set(); uniq = []
    for s, w in cases:
        key = (s[0], round(s[1], 3), round(w, 3))
        if key not in seen: seen.add(key); uniq.append((s, w))
    done = set()
    try:
        with open(out) as fh:
            done = {(r[0], round(float(r[1]), 3), round(float(r[4]), 3)) for r in list(csv.reader(fh))[1:]}
    except FileNotFoundError:
        with open(out, "w", newline="") as fh: csv.writer(fh).writerow(HEADER)
    todo = [(s, w, FACTOR) for s, w in uniq if (s[0], round(s[1], 3), round(w, 3)) not in done]
    print(len(todo), "runs", flush=True)
    with ProcessPoolExecutor(4) as pool, open(out, "a", newline="") as fh:
        wr = csv.writer(fh)
        for row in pool.map(run, todo):
            wr.writerow([row[0], *(round(x, 3) for x in row[1:])]); fh.flush()
