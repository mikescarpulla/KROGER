# Problems

Research calculations whose results are reported, not checked against
tolerances (the checks are in `examples/`).  Each has a Python
twin in pyKROGER 2.0 (`pyKROGER_v2.0/problems/`, lower-case name).

| Script | What it does |
|---|---|
| `Ga2O3_thick_wafer_kinetics.m` | A 600 um beta-Ga2O3 wafer cut on (001), annealed by KROGER.D3RP1D at 1273 K in 1 atm O2 for 1e7 s (the anneal of `examples/E11`, which uses a 10 um wafer), from two uniform initial states: (1) 3e18 cm^-3 Sn and 2e16 cm^-3 Ga vacancies; (2) the same plus `added_O_vacancies` O vacancies (1e17 cm^-3). |

## Ga2O3 thick-wafer kinetics

The settings are at the top of the script (`thickness_um`, `Sn_total`,
`Ga_vacancies`, `added_O_vacancies`, `scenario_names`, `make_plots`).  Each initial
state is the local equilibrium at the anneal temperature of the given defect
totals: KROGER.EQ with the Ga, O and Sn defect totals fixed (Sn_Ga counts as a
Ga deficit of one and an Sn excess of one, a Ga vacancy as a Ga deficit of one,
an O vacancy as an O deficit of one).  This spreads the Ga vacancies over the
split configurations and the V_Ga-Sn_Ga pairs, and the O vacancies over the
three O sites and their complexes; `conditions.init_mode = 'user'` then starts
the anneal from it (run the script from the `problems` folder).

For each scenario the script prints, at the wafer centre, the change over the
last output interval, the comparison with equilibrium with the ambient (Sn
fixed) and with local equilibrium at the local Ga, O and Sn content, the
largest defect families, the depth of the V_Ga in-diffusion front and of the
layer healed of O vacancies, and saves the result
(`Ga2O3_thick_wafer_kinetics_scenario<n>.mat`).  It needs the G
thermochemistry functions of Ga2O3, Ga and O2 and takes about 10 min per
scenario.

Results with the December 2026 database (Python, 754 and 764 steps; on a 10 um test wafer the MATLAB script, run in Octave, gives the same steps and results):

- Both scenarios: the Ga vacancies diffuse in from the surfaces (Lee et al.'s
  V_Ga diffusivity, 2.1e-6 cm^2/s normal to (001) at 1273 K) and reach their
  ambient equilibrium through the whole 600 um wafer by 1e7 s: 1.0e18 cm^-3
  in all forms at the centre (from 2e16), mostly V_Ga1,ic and V_Ga-Sn_Ga
  pairs, which compensate part of the Sn (Ec - EF = 1.03 eV at the centre,
  from 0.37 eV).  The surfaces advance 7.7 nm.
- Scenario 1: O vacancies diffuse in slowly from the surfaces (neutral V_O
  migrate over 2.6 eV); at the centre they are still 1.4e12 cm^-3 at 1e7 s
  against 8.6e13 in ambient equilibrium.
- Scenario 2: the added O vacancies stay.  At the centre V_O2 is 9.6e16 of
  the initial 9.7e16 cm^-3 at 1e7 s; the layer healed by O interstitials from
  the surfaces is 6.9 um deep, and a parabolic front would need ~2e10 s to
  reach the centre.  The centre is therefore far from local equilibrium in
  its O-vacancy families (V_O2 is 200 times its local-equilibrium value).
