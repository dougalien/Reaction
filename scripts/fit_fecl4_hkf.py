"""HKF parameters for FeCl4-2 fitted to Testemale et al. 2009 (Chem Geol 264:295) Table 4 ('This study',
log K of FeCl4-2 = Fe+2 + 4Cl-, 500 bar): 200 C -1.2 (90% +/-0.6), 300 C -4.0 (+/-0.6), 400 C -8.4 (bound < -8.1),
450 C -13 (bound < -11.1); 25 C 6.2 (Liu et al. 2007 value retained; > 2.2), 100 C 4.8 (> 1.5): all six fitted.
Method: isocharged, isostructural analog (tetrahedral CoCl4-2, OBIGT row LBT+11): a1-a4, c2 and omega taken from the
analog; dGf, S and c1 fitted (variant A); variant B also frees omega. Fe+2 and Cl- from OBIGT (Reaction loader).
Weights: sigma 1.0 at 25/100 C (one-sided bounds only, assumed), 0.36 at 200/300 C (90% +/-0.6 -> 1 sigma), 0.3 assumed at 400/450 C (stated as values with one-sided bounds)."""
import sys, json, math
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from scipy.optimize import least_squares
from reaction.thermo.obigt import load_obigt, _row_to_species
from pathlib import Path
OB = Path(__file__).resolve().parents[1] / "src" / "reaction" / "data" / "reference" / "OBIGT"
data = load_obigt(OB, ("inorganic_aq.csv",))
fe, cl = data.get("Fe+2", "aq").eos, data.get("Cl-", "aq").eos
R = 8.314462618
CO = dict(G=-134150, H="NA", S=19.55, Cp=72.09, V=27.74, a1=6.5467, a2=8.2069, a3=2.013, a4=-3.1183, c1=76.3357, c2=11.6389, w=2.9159)
def row(G, S, c1, w, Cp="NA", V="NA"):
    return {"name": "FeCl4-2", "abbrv": "NA", "formula": "FeCl4-2", "state": "aq", "ref1": "TBL+09", "ref2": "fit", "date": "2026-12-08",
            "model": "HKF", "E_units": "cal", "G": f"{G:.4f}", "H": "NA", "S": f"{S:.6f}", "Cp": Cp, "V": V,
            "a1.a": f"{CO['a1']}", "a2.b": f"{CO['a2']}", "a3.c": f"{CO['a3']}", "a4.d": f"{CO['a4']}", "c1.e": f"{c1:.6f}",
            "c2.f": f"{CO['c2']}", "omega.lambda": f"{w:.6f}", "z.T": "-2"}
def sp(G, S, c1, w): return _row_to_species(row(G, S, c1, w), "fit").eos
def logkd(eos, tc, p=500.0):
    t = tc + 273.15
    dg = fe.gibbs(t, p) + 4 * cl.gibbs(t, p) - eos.gibbs(t, p)
    return -dg / (R * t * math.log(10))
TT = np.array([25.0, 100.0, 200.0, 300.0, 400.0, 450.0]); Y = np.array([6.2, 4.8, -1.2, -4.0, -8.4, -13.0]); SIG = np.array([1.0, 1.0, 0.36, 0.36, 0.3, 0.3])
res = {}
for var in ("A", "B"):
    def f(x):
        G, S, c1 = x[0] * 1e3, x[1], x[2]; w = x[3] if var == "B" else CO["w"]
        e = sp(G, S, c1, w); return (np.array([logkd(e, t) for t in TT]) - Y) / SIG
    x0 = [CO["G"] / 1e3, CO["S"], CO["c1"]] + ([CO["w"]] if var == "B" else [])
    r = least_squares(f, x0, diff_step=1e-4)
    G, S, c1 = r.x[0] * 1e3, r.x[1], r.x[2]; w = r.x[3] if var == "B" else CO["w"]
    e = sp(G, S, c1, w)
    fitv = {t: round(logkd(e, t), 2) for t in (25.0, 100.0, 200.0, 300.0, 366.0, 400.0, 450.0)}
    pdep = {p: round(logkd(e, 400.0, p), 2) for p in (400.0, 500.0, 700.0, 1000.0)}
    res[var] = dict(G=G, S=S, c1=c1, w=w, Cp=e.heat_capacity_298() / 4.184, V=e.volume_298(), chi2=float(np.sum(r.fun ** 2)), logkd=fitv, logkd_400C_vs_P=pdep)
    print(var, json.dumps(res[var], default=float))
# reference: analog CoCl4-2 itself and Testemale values
print("target", dict(zip(TT.tolist(), Y.tolist())), "bounds 25C >2.2, 100C >1.5, 400C <-8.1, 450C <-11.1")
json.dump(res, open(Path(__file__).with_suffix(".json"), "w"), indent=1, default=float)
