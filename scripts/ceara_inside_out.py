"""Can a Ceara Rise foram test dissolve preferentially from the inside?  (2026-12-06)

Three checks, all with the oceanographic constants of reaction.marine (Lueker K1/K2, Mucci 1983 Ksp, Millero
1995 pressure) and the in-situ seawater calcite rate of Naviaux et al. (2019, Mar. Chem. 215):

  A. The toy K(T,P) (dH -10 kJ/mol, dV -40 cm3/mol) against Mucci + Millero.
  B. Bottom-water delta[CO3] = [CO3] - [CO3]sat at the Ceara core tops (GLODAP st 198, 484, 39), the depth where
     it falls to +13 umol/kg (Johnstone et al. 2010, Mar. Micropal. 77, 58: "Inner chamber walls began to
     dissolve at delta[CO3] values of 12-14 umol/kg") and the weight change that their slope
     (~0.4 ug per umol/kg) predicts between the Broecker & Clark (2001) Ceara cores (2.82, 3.55, 4.00 km).
  C. A two-compartment test (inside water / outside water) sinking through st 198 and then lying on the
     seafloor, with exchange ke through the aperture (diffusive access conductance 2 D a of a hole of radius a in
     a thin wall, D of CO3 2- from Zeebe 2011 GCA 75, 2483) and optional respiration of the test's own cytoplasm
     inside it.  Reports the inside-outside lag, the lowest inside Omega, and how much of the test the
     cytoplasm CO2 dissolves from the inside before it leaks out.

    python scripts/ceara_inside_out.py
"""
import math
import numpy as np
from reaction import marine
from reaction.kinetics import seawater_rate_law
from reaction.app.engine import sinking_speed
from reaction.app.scenario import (Scenario, WATER_PROFILE_CEARA as P198,
                                   WATER_PROFILE_CEARA_2015 as P484, WATER_PROFILE_CEARA_1972 as P39)

M_CACO3 = 100.087          # g/mol
RHO_SW = 1.03              # kg/L, deep seawater (enough for unit conversion)
pb = lambda z: 1.01325 + z * 1033 * 9.81 / 1e5      # same hydrostatic pressure as ceara_transit.py

# ---------------- A. toy K(T,P) vs Mucci + Millero ----------------
print("== A. calcite Ksp: toy vs Mucci (1983) + Millero (1995) ==")
R = 8.314462618
def lnK(t, p): return math.log(marine.constants(35.0, t, p).ksp_calcite)
dH = -R * (lnK(25, 1.01325) - lnK(2, 1.01325)) / (1 / 298.15 - 1 / 275.15) / 1000
dV = -(lnK(2, 101.0) - lnK(2, 1.01325)) * 83.14462618 * 275.15 / 100.0
print(f"apparent dH (2-25 C, S 35, 1 atm) = {dH:.1f} kJ/mol   [toy: -10]")
print(f"dV at 2 C, first 100 bar = {dV:.1f} cm3/mol   [toy: -40]  (Millero a0+a1 t = {-48.76+0.5304*2:.1f})")
for z in (0, 1000, 3000, 4500):
    print(f"  z {z:5d} m: Ksp(2 C, P)/Ksp(2 C, 1 atm) = {math.exp(lnK(2, pb(z)) - lnK(2, 1.01325)):.2f}")

# ---------------- B. delta CO3 at the core tops ----------------
stations = {"198 (1994)": P198, "484 (2015)": P484, "39 (1972)": P39}
def dco3(prof, z):
    t, s, ta, dic = Scenario(water_profile=prof).profile_at(z)
    cs = marine.solve(s, t, pb(z), ta, dic)
    return 1e6 * (cs.co3 - cs.co3 / cs.omega_calcite), cs.omega_calcite
cores = [2807, 3057, 3159, 3295, 3364, 3534, 3636, 3727, 3795, 4000, 4284, 4330, 4557, 4580]  # Cullen & Curry 1997
print("\n== B. bottom-water delta[CO3] (umol/kg) at the Cullen & Curry core-top depths ==")
print("depth  " + "  ".join(f"{k:>11s}" for k in stations))
for z in cores:
    print(f"{z:5d}  " + "  ".join(f"{dco3(p, z)[0]:11.1f}" for p in stations.values()))
def depth_where(prof, target):
    zs = np.arange(2000.0, 5200.0, 5.0)
    v = np.array([dco3(prof, z)[0] for z in zs])
    i = np.where(v <= target)[0]
    return zs[i[0]] if len(i) else float("nan")
print("\ndepth (m) where delta[CO3] reaches: +14, +12 (Johnstone inner-wall onset), 0 (saturation), -20 (crusts only)")
for k, p in stations.items():
    print(f"  st {k}: {depth_where(p, 14):.0f}, {depth_where(p, 12):.0f}, {depth_where(p, 0):.0f}, {depth_where(p, -20):.0f}")
print("\nJohnstone slope 0.4 ug per umol/kg applied below the +13 onset, Broecker & Clark (2001) core depths:")
for k, p in stations.items():
    loss = [0.4 * max(0.0, 13.0 - dco3(p, z)[0]) for z in (2820, 3550, 4000)]
    print(f"  st {k}: predicted loss 2.82/3.55/4.00 km = " + " / ".join(f"{x:.1f}" for x in loss) + " ug")

# ---------------- C. two-compartment test ----------------
law = seawater_rate_law("calcite")                         # Naviaux et al. 2019 in-situ
card = Scenario(water_profile=P198)
SEAFLOOR = 4707.0                                          # st 198, as ceara_transit.py
T_BOT, S_BOT, TA_BOT, DIC_BOT = card.profile_at(SEAFLOOR)

def d_co3_2c():                                            # Zeebe (2011) Table 2 fit, CO3 2-, m2/s -> cm2/s
    return 5.4468e-9 * ((275.15 / 210.2646) - 1) ** 2.1929 * 1e4

def geometry(m0_ug=20.0, d_um=350.0, a_um=25.0):
    v_cm3 = math.pi / 6 * (d_um * 1e-4) ** 3 - m0_ug * 1e-6 / 2.71
    return v_cm3, 2 * d_co3_2c() * (a_um * 1e-4) / v_cm3

def inside_rate(tt, s, p, ta, dic, resp, area_in, kev):
    """Quasi-steady inside water (valid when 1/ke, minutes, is short against every other time scale):
    ke V (DIC_out - DIC_in) + resp + r_in = 0 and ke V (TA_out - TA_in) + 2 r_in = 0, with
    r_in = area_in * rate(Omega_in).  r_in is found by bisection (the residual rises with r_in).
    Returns r_in (mol/s) and Omega_in."""
    def om(r):
        return marine.solve(s, tt, p, ta + 2 * r / kev, dic + (resp + r) / kev).omega_calcite
    def f(r):
        return r - area_in * law.rate_per_m2(tt, math.log10(om(r)))
    hi = area_in * law.rate_per_m2(tt, -3.0) + 1e-30
    if f(0.0) >= 0.0:
        return 0.0, om(0.0)
    lo = 0.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return lo, om(lo)

D_O2 = 1.02e-9 * 1e4 * (275.15 / 273.15)   # cm2/s; Zeebe (2011) CO2(aq) at 0 C as a stand-in for O2 (both small neutral gases)

def o2_cap(a_um, o2_umol_kg):
    """Most aerobic respiration the aperture can feed: inside O2 drawn to zero, supply = 2 D a [O2]out (mol C/s,
    1 O2 per C)."""
    return 2 * D_O2 * (a_um * 1e-4) * o2_umol_kg * 1e-6 * RHO_SW * 1e-3

def run(m0_ug=20.0, d_um=350.0, a_um=25.0, ssa=2.0, f_in=0.5, c0_ug=0.0, kd_day=1.0, z0=100.0, sea_days=60.0,
        o2=250.0):
    """Sink from z0 to the st-198 seafloor (Takahashi & Be speed), then lie in st-198 bottom water.
    Explicit steps: 1 h while sinking, then min(6 h, 0.05/kd) on the seafloor."""
    v_cm3, ke = geometry(m0_ug, d_um, a_um)
    kev = ke * v_cm3 * 1e-3 * RHO_SW                       # kg/s
    w = sinking_speed(m0_ug)
    t_sink = (SEAFLOOR - z0) / w
    kd = kd_day / 86400.0
    t, m, corg, lost_in, lost_out, lost_in_sink = 0.0, m0_ug, c0_ug, 0.0, 0.0, 0.0
    min_om, z_in, z_out = 9.9, float("nan"), float("nan")
    t_end = t_sink + sea_days * 86400
    while t < t_end:
        sinking = t < t_sink
        dt = 3600.0 if sinking else 12 * 3600.0
        if not sinking and corg < 0.005 * max(c0_ug, 1e-9) and t > t_sink + 60 * 86400: break
        if sinking:
            z = z0 + w * t; tt, s, ta, dic = card.profile_at(z)
        else:
            z, tt, s, ta, dic = SEAFLOOR, T_BOT, S_BOT, TA_BOT, DIC_BOT
        p = pb(z)
        resp = min(kd * corg * 1e-6 / 12.011, o2_cap(a_um, o2))
        area = ssa * m * 1e-6
        r_in, om_in = inside_rate(tt, s, p, ta, dic, resp, f_in * area, kev)
        om_out = marine.solve(s, tt, p, ta, dic).omega_calcite
        r_out = (1 - f_in) * area * law.rate_per_m2(tt, math.log10(om_out))
        if sinking and om_in < 1 and math.isnan(z_in): z_in = z
        if sinking and om_out < 1 and math.isnan(z_out): z_out = z
        min_om = min(min_om, om_in)
        din, dout = r_in * M_CACO3 * 1e6 * dt, r_out * M_CACO3 * 1e6 * dt
        lost_in += din; lost_out += dout; m -= din + dout
        if sinking: lost_in_sink += din
        corg = max(corg - resp * 12.011e6 * dt, 0.0)
        t += dt
    return dict(ke=ke, ke_per_h=ke * 3600, v_nl=v_cm3 * 1e6, w_m_day=w * 86400, lag_m=w / ke,
                z_in_horizon=z_in, z_out_horizon=z_out, min_om_in=min_om,
                lost_in_pct=100 * lost_in / m0_ug, lost_out_pct=100 * lost_out / m0_ug,
                lost_in_sinking_pct=100 * lost_in_sink / m0_ug, corg_left=corg, days=t / 86400)

def toy_lag(ke_per_h, z0=3000.0):
    """Inside-water lag with NO reaction and NO respiration: the inside DIC/TA relax to the outside at ke.
    Exact ODE on a 1 m grid; returns the depth where inside and outside cross Omega = 1."""
    w = sinking_speed(20.0); ke = ke_per_h / 3600
    tt, s, ta_in, dic_in = card.profile_at(z0); z = z0; zi = zo = float("nan"); dz = 1.0
    while z < SEAFLOOR:
        tt, s, ta, dic = card.profile_at(z); dt = dz / w
        a = 1 - math.exp(-ke * dt); ta_in += a * (ta - ta_in); dic_in += a * (dic - dic_in)
        if math.isnan(zi) and marine.solve(s, tt, pb(z), ta_in, dic_in).omega_calcite < 1: zi = z
        if math.isnan(zo) and marine.solve(s, tt, pb(z), ta, dic).omega_calcite < 1: zo = z
        z += dz
    return zi, zo

print(f"\n== C. two-compartment test, st 198, 20 ug, D(CO3 2-, 2 C) = {d_co3_2c():.2e} cm2/s (Zeebe 2011) ==")
for a in (5, 10, 25, 50):
    v, ke = geometry(a_um=a)
    print(f"  d 350 um, inside water {v*1e6:.1f} nL, aperture radius {a:2d} um: ke {ke:.2e} /s = {ke*3600:6.1f} /h, "
          f"lag w/ke = {sinking_speed(20.0)/ke:.2f} m (w {sinking_speed(20.0)*86400:.0f} m/day)")
for keh in (0.05, 1.0, 15.0):
    zi, zo = toy_lag(keh)
    print(f"  no reaction, ke {keh:5.2f} /h: inside water crosses Omega=1 at {zi:.0f} m, outside at {zo:.0f} m (lag {zi-zo:.0f} m)")
r = run(c0_ug=0.0)
print(f"no respiration, aperture 25 um: lost inside {r['lost_in_pct']:.3f}%, outside {r['lost_out_pct']:.3f}% (sinking + 60 d in bottom water)")
print(f"\nO2 cap on respiration inside (aperture a, [O2]out 250 umol/kg): " + ", ".join(
    f"a {a} um: {o2_cap(a, 250)*86400*12.011e6:.4f} ug C/day" for a in (10, 25, 50)))
print("\nwith the test's own cytoplasm respiring inside (C0 ug C, decay kd /day, capped by O2 supply), run until it is gone:")
print("   C0   kd  SSA  a_um  O2 | min Omega_in | % dissolved inside: sinking / total | % of resp. CO2 used | stoich. max % | days")
rows = []
cases = [(c0, 1.0, ssa, a, 250.0) for c0 in (0.845, 2.0) for ssa in (0.5, 2.0, 8.0) for a in (10, 25, 50)]
cases += [(0.845, 0.1, 2.0, 25, 250.0), (0.845, 10.0, 2.0, 25, 250.0), (0.845, 1.0, 2.0, 25, 150.0), (0.845, 1.0, 2.0, 25, 300.0)]
for c0, kd, ssa, a, o2 in cases:
    r = run(c0_ug=c0, kd_day=kd, ssa=ssa, a_um=a, o2=o2, sea_days=3000.0)
    used = r["lost_in_pct"] / 100 * 20.0 / M_CACO3 / ((c0 - r["corg_left"]) / 12.011)
    mx = 100 * (c0 / 12.011) * M_CACO3 / 20.0
    rows.append((c0, kd, ssa, a, o2, r["min_om_in"], r["lost_in_sinking_pct"], r["lost_in_pct"], 100 * used, mx, r["days"]))
    print(f"{c0:5.2f} {kd:4.1f} {ssa:4.1f} {a:4d} {o2:4.0f} | {r['min_om_in']:12.3f} | {r['lost_in_sinking_pct']:10.3f} / {r['lost_in_pct']:7.3f}"
          f" | {100*used:18.1f} | {mx:12.1f} | {r['days']:6.0f}")
import csv
with open("/tmp/inside_out_runs.csv", "w", newline="") as fh:
    wr = csv.writer(fh); wr.writerow(["c0_ugC", "kd_per_day", "ssa_m2_g", "aperture_um", "o2_umol_kg", "min_omega_in",
                                      "pct_lost_inside_while_sinking", "pct_lost_inside_total", "pct_resp_CO2_used", "stoich_max_pct", "days"])
    wr.writerows([[f"{x:.4g}" for x in r] for r in rows])

# ---------------- D. mass lost where the counts collapse (Johnstone slope) ----------------
print("\n== D. Johnstone et al. (2010) slope (~0.4 ug per umol/kg below the +13 onset) at the core tops near the break ==")
print("core depth % whole | loss ug st198/st484/st39 | as % of Broecker & Clark (2001) Ceara Holocene weights 38 ug (G. sacculifer) / 45 ug (N. dutertrei)")
for z, pw in [(4000, 89), (4284, 81), (4330, 88), (4557, 29), (4580, 20)]:
    l = [0.4 * max(0.0, 13.0 - dco3(p, z)[0]) for p in stations.values()]
    print(f"{z} {pw:3d}% | " + "/".join(f"{x:.1f}" for x in l) + f" | {100*min(l)/38:.0f}-{100*max(l)/38:.0f}% / {100*min(l)/45:.0f}-{100*max(l)/45:.0f}%")
