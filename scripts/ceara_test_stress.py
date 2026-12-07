"""Mechanical load on a foram test vs water and sediment depth (Ceara Rise).

Water: hydrostatic pressure acts on both sides of an open (aperture + pores)
water-filled test, so the net differential load is zero. Shown only as the
load a SEALED test of the same size would carry, for scale.
Sediment: effective (grain-to-grain) vertical stress of a uniform-porosity
column, sigma' = (1-phi)(rho_s - rho_w) g z  (Terzaghi; pore pressure removed).
Force on a test = sigma' x projected area (pi r^2). Compared with Burke & Hull
(2017) pristine crushing forces, 0.47 N (T. sacculifer, O. universa) and
1.07 N (keeled species), and with modelled burrow-wall forces of Nereis virens,
0.10-0.22 N, pharyngeal stress 4408 Pa (Dorgan et al. 2007, JEB 210, 4198).
"""
import numpy as np, csv, sys
g = 9.81
rho_w = 1028.0          # bottom water, kg/m3 (2 C, S 34.9, surface ref)
rho_sw_col = 1040.0     # mean in-situ density of a 4-5 km column, kg/m3
rho_s = 2710.0          # calcite grain density, kg/m3
d_test = 350e-6         # m, the 20 ug test used throughout the paper
A = np.pi*(d_test/2)**2
crush = {"pristine T. sacculifer/O. universa": 0.47, "pristine keeled": 1.07}
out = sys.argv[1] if len(sys.argv) > 1 else "ceara_test_stress.csv"

rows = []
for z_w in [2800, 3500, 4000, 4476, 4700]:
    P = rho_sw_col*g*z_w
    rows.append(("water", z_w, "", P, 0.0, P*A))
for phi in (0.65, 0.75, 0.85):
    for z_s in [0.01, 0.05, 0.10, 0.20, 0.50, 1.0, 10.0]:
        s = (1-phi)*(rho_s-rho_w)*g*z_s
        rows.append(("sediment", z_s, phi, s, s*A, ""))
with open(out, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["setting", "depth_m", "porosity", "stress_Pa",
                "net_force_on_test_N", "force_if_sealed_N"])
    w.writerows(rows)
print(f"test d = {d_test*1e6:.0f} um, projected area = {A:.3e} m2")
for r in rows:
    if r[0] == "water":
        print(f"water {r[1]:5d} m: P = {r[3]/1e6:5.1f} MPa, net force 0 N, sealed-test force {r[5]:.2f} N")
    else:
        print(f"sed {r[1]:5.2f} m phi {r[2]}: sigma' = {r[3]:8.1f} Pa, force {r[4]:.2e} N, "
              f"crush/force = {0.47/r[4]:.1e}")
b = 4408*A
print(f"burrow-wall stress 4408 Pa on test: {b:.2e} N; crush/force {0.47/b:.0f}")
