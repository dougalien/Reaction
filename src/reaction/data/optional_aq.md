# optional_aq.csv: aqueous species that enter a run only when a card asks for them

Rows use the OBIGT csv layout (cal, SUPCRT scaling). `eosdb.load_eos_database` adds them to the database
with `Species.subtype = "optional"`, and a reaction network includes them only when named in `optional=`
(`Network`, `System`, `speciate`). Default runs are therefore unchanged.

## FeCl4-2 (card option `fecl4`)

- Source of the log K: Testemale, Brugger, Liu, Etschmann, Hazemann (2009), Chem. Geol. 264, 295-310,
  doi:10.1016/j.chemgeo.2009.03.014, Table 4 ("This study"), log K of FeCl4-2 = Fe+2 + 4 Cl- at 500 bar:
  25 C 6.2, 100 C 4.8, 200 C -1.2, 300 C -4.0, 400 C -8.4, 450 C -13 (XANES, 0.55-5.1 m Cl; 90 % ranges
  > 2.2, > 1.5, +/-0.6, +/-0.6, < -8.1, < -11.1).
- HKF parameters: a1-a4 and c2 from the isocharged, tetrahedral analog CoCl4-2 (OBIGT LBT+11); dGf, S, c1
  and omega fitted to the six values (weights 1/sigma: 1.0 at 25 and 100 C, 0.36 at 200 and 300 C, 0.3
  at 400 and 450 C). Fit log K: 6.69, 3.04, -0.85, -4.26, -8.33, -13.02 (all inside the 90 % ranges).
  H is not given (not needed for G(T, P)); Cp and V are the HKF values at 25 C from these parameters.
- Limits: the data are at 500 bar only, so the pressure dependence comes from the analog's a1-a4 and the
  fitted omega and is not checked against measurements. Testemale et al. fitted with B-dot activity
  coefficients and their own FeCl+ and FeCl2 values; with this option Reaction keeps OBIGT's FeCl+ and
  FeCl2 (Sverjensky et al. 1997), which match theirs within 0.5 log units at 300-450 C.
  The species applies at high bulk Cl/Fe (about 10-160 by mole in their solutions; Scholten et al. 2019,
  GCA 252, 126). The FeCl3- species is not added: Testemale et al. found that it did not fit their spectra.
