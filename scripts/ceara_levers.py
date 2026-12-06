"""Which sediment-model lever brings the Ceara model's test mass loss down to the mass constraints?  (2026-12-06)

Varies, one grid, at five Cullen & Curry (1997) core-top depths on the regional O2 trend of ceara_surface.py:
  beta (CO2 per O2): 0.55, 0.64, 0.77 (Hales & Emerson 1997 Eqn. 3 cases, as in porewater.py)
  respiration e-folding depth: 0.3, 0.5, 1.0 cm (0.3 cm = H&E's 3 mm scale for ~70% of the O2 uptake)
  sedimentation: 1.85 (M&S/C&L Holocene midpoint), 2.5, 4.3 cm/kyr (ODP Leg 154 Site 927)
Everything else as ceara_surface.run (k 125 %/day, n 4.5, porosity 0.65, 10 cm mixed layer, Boudreau Db, 20 cm burial).

    python scripts/ceara_levers.py out.csv        (about 12 minutes on 4 cores; reruns skip done cases)
"""
import csv, dataclasses, sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from ceara_bracket import boudreau_db, kept_pct, pressure_bar
from ceara_surface import trend_site

DEPTHS = (2807.0, 3534.0, 4000.0, 4330.0, 4580.0)
BETAS = (0.55, 0.64, 0.77)
LS = (0.3, 0.5, 1.0)
WS = (1.85, 2.5, 4.3)

def run(case):
    from reaction.app.engine import Engine
    from reaction.app.scenario import example_card
    z, beta, L, w = case
    name, z, caco3, o2 = trend_site(z)
    p = pressure_bar(z)
    card = dataclasses.replace(
        example_card("ceara"), sinking=False, depth_axis=False, burial=True, p_start_bar=p, p_end_bar=p, steps=21,
        sedimentation_cm_kyr=w, burial_depth_cm=20.0, sediment_column=True, porosity=0.65, caco3_wt_pct=caco3,
        sediment_k_pct_day=125.0, sediment_n=4.5, o2_flux_umol_cm2_yr=o2, co2_per_o2=beta, respiration_depth_cm=L,
        mixed_layer_cm=10.0, biodiffusion_cm2_yr=boudreau_db(w))
    return z, o2, beta, L, w, kept_pct(Engine().run(card), "calcite")

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "ceara_levers.csv"
    done = set()
    try:
        with open(out) as f:
            done = {tuple(round(float(x), 3) for x in (r[0], r[2], r[3], r[4])) for r in list(csv.reader(f))[1:]}
    except FileNotFoundError:
        with open(out, "w", newline="") as f:
            csv.writer(f).writerow(["depth_m", "o2_flux", "beta", "resp_depth_cm", "sed_cm_kyr", "foram_kept_pct"])
    cases = [(z, b, L, w) for z in DEPTHS for b in BETAS for L in LS for w in WS if (z, b, L, w) not in done]
    with ProcessPoolExecutor(4) as pool, open(out, "a", newline="") as f:
        wr = csv.writer(f)
        for row in pool.map(run, cases):
            wr.writerow([round(x, 3) for x in row]); f.flush()
