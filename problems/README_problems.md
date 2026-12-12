# Problems

Research calculations whose results are reported, not checked against
tolerances (the checks are in `examples/`).  Each has a Python
twin in pyKROGER 2.0 (`pyKROGER_v2.0/problems/`, lower-case name).

| Script | What it does |
|---|---|
| `Ag_TID_sim/` | A β-Ga₂O₃ Schottky diode (7 µm at 1e16 cm⁻³ on 2 µm at 5e18 cm⁻³, 300 K) ramped to −100 V and struck by a heavy ion (5e18 cm⁻³ electron-hole pairs through the structure), followed to 1e6 s by KROGER.D3RP1D-TD. The problem is the plain-text file `Ag_TID_sim_problem.json`. |
| `Ga2O3_thick_wafer_kinetics.m` | A 600 um beta-Ga2O3 wafer cut on (001), annealed by KROGER.D3RP1D at 1273 K in 1 atm O2 for 1e7 s (the anneal of `examples/E11`, which uses a 10 um wafer), from two uniform initial states: (1) 3e18 cm^-3 Sn and 2e16 cm^-3 Ga vacancies; (2) the same plus `added_divacancies` V_Ga-V_O divacancies (1e17 cm^-3 of V_Ga1,ib-V_O1, the database's only V_Ga-V_O complex). |

## Ga2O3 thick-wafer kinetics

The settings are at the top of the script (`thickness_um`, `Sn_total`,
`Ga_vacancies`, `added_divacancies`, `divacancy_name`, `scenario_names`,
`make_plots`).  Each initial state is the local equilibrium at the anneal
temperature of the given defect totals: KROGER.EQ with the Ga, O and Sn defect
totals fixed (Sn_Ga counts as a Ga deficit of one and an Sn excess of one, a Ga
vacancy as a Ga deficit of one, a divacancy as a deficit of one Ga and one O).
This spreads the Ga vacancies over the split configurations and the V_Ga-Sn_Ga
pairs.  In scenario 2 the divacancies are held at their total in that
calculation (KROGER.EQ `fixed_defects`), so only their charge states follow
local equilibrium; `conditions.init_mode = 'user'` then starts the anneal from
it (run the script from the `problems` folder).

For each scenario the script prints, at the wafer centre, the change over the
last output interval, the comparison with equilibrium with the ambient (Sn
fixed) and with local equilibrium at the local Ga, O and Sn content, the
largest defect families, the depth of the V_Ga in-diffusion front and of the
layer healed of O vacancies, the divacancies at the surface and the centre,
and saves the result
(`Ga2O3_thick_wafer_kinetics_scenario<n>.mat`).  It needs the G
thermochemistry functions of Ga2O3, Ga and O2 and takes 13-19 min per
scenario in Python.

Results with the December 2026 database (Python, 754 and 738 steps; on a 10 um test wafer the MATLAB script, run in Octave, gives the same results, in the same number of steps to within one):

- Both scenarios: the Ga vacancies diffuse in from the surfaces (Lee et al.'s
  V_Ga diffusivity, 2.1e-6 cm^2/s normal to (001) at 1273 K) and reach their
  ambient equilibrium through the whole 600 um wafer by 1e7 s: 1.0e18 cm^-3
  in all forms at the centre (from 2e16), mostly V_Ga1,ic and V_Ga-Sn_Ga
  pairs, which compensate part of the Sn (Ec - EF = 1.03 eV at the centre,
  from 0.37-0.38 eV).  The surfaces advance 7.7 nm (7.4 nm in scenario 2).
- Scenario 1: O vacancies diffuse in slowly from the surfaces (neutral V_O
  migrate over 2.6 eV); at the centre they are still 1.4e12 cm^-3 at 1e7 s
  against 8.6e13 in ambient equilibrium.
- Scenario 2: the divacancies stay.  At the centre V_Ga1,ib-V_O1 is still
  1.0e17 cm^-3 at 1e7 s, which is also its local-equilibrium value at the
  centre's Ga and O content (the extra vacancies stay bound as divacancies),
  against 8.6e13 in ambient equilibrium.  Only a 0.11 um layer at each
  surface has lost them (1.1e14 cm^-3 at the surface); a parabolic front
  would need ~7e13 s to reach the centre.  The Ga-vacancy total at the
  centre (1.06e18 cm^-3) includes the divacancies.  The free O vacancies at
  the centre are still rising towards local equilibrium (V_O2 2.1e11 against
  5.9e11 cm^-3): holding the divacancies at exactly 1e17 in the initial
  state leaves the free V_O a little below it.

## Ag_TID_sim (heavy-ion strike in a reverse-biased β-Ga₂O₃ Schottky diode)

**Files** (`problems/Ag_TID_sim/`, with a Python twin in `pyKROGER_v2.0/problems/ag_tid_sim/`):
- `Ag_TID_sim_problem.json`: the whole problem as a D3RP problem definition file (`D3RP/README_D3RP.md`), the same file in both repositories. Edit it in a text editor to change the problem.
- `Ag_TID_sim_run.m`: runs it and saves `Ag_TID_sim_stage1.mat` (the ramp) and `Ag_TID_sim_stage2.mat` (after the strike, times from the strike). Open them with `D3RP_results_viewer`.
- `Ag_TID_sim_make_problem.m`: shows how the file was made from a conditions struct.
- `Ag_TID_sim_build_databases.m`: writes the databases (`Ag_TID_sim_defects.mat/.json`, `Ag_TID_sim_rxns.mat/.json`).

**Databases.** A simplified copy of the β-Ga₂O₃ D3RP databases:
- the band electrons and holes and STH₁ (0.4 eV above E_v on O1 sites);
- an anonymous midgap donor D_mid made of a fictitious element X (total 0 in this problem);
- reactions: SRH capture by D_mid, band-to-band recombination (1e-11 cm³/s, placeholder), self-trapping h⁺ → STH₁ at 1e12 s⁻¹ with no barrier, and STH₁ + e⁻ → 0 with σ = 1e-18 cm². Every reverse rate follows from detailed balance.

**Problem.**
- Doping is a fixed ionized charge per layer (`conditions.layers`).
- Left: Schottky contact with the metal's E_F 1.2 eV below E_c and surface recombination velocities of 10, 10 and 0 cm/s (e⁻, h⁺, STH₁). Right: ohmic.
- Mobilities 100, 1 and 0.01 cm²/Vs.
- Protocol: thermal equilibrium at 0 V; ramp to −100 V in 1 s; at t = 1 s add 5e18 cm⁻³ electrons and holes through all 9 µm (4.5e15 cm⁻²); hold at −100 V to 1e6 s.

**Results** (Python 266 + 2483 steps in 2.5 min; MATLAB in Octave 266 + 2479 steps, the same results within 5e-5 of the pulse):
- At −100 V the drift layer is depleted to 3.335 µm; the abrupt-junction formula gives 3.341 µm.
- After the strike the holes self-trap within ~1 ps. The electron-STH₁ plasma screens the applied field.
- 92 % of the pairs recombine as STH₁ + e⁻ by 1 µs (~10 ns at 5e18 cm⁻³ electrons). The re-forming depletion layer sweeps the excess electrons into the n⁺ layer (below 1 % of the pulse by ~0.6 µs).
- 7.7 % of the holes reach the Schottky contact as STH₁ by ~10 µs. That is the charge that passes through the external circuit (7.66 % of the pulse).
- At the contact they form a ~1 nm sheet (6.8e21 cm⁻³, 36 % of the O1 sites). It empties only as detrapped holes cross into the metal at 10 cm/s: half by ~0.6 s, 99 % by ~6 s, with no external current.
- Limits: 1D (the pairs are spread over the area); the sheet is resolved only by the 1 nm first cell; currents below ~1e-8 A/cm² are round-off.
