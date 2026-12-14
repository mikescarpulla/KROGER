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
- Versions 2-10: `Ag_TID_sim_v<n>_problem.json` (with `Ag_TID_sim_v2_rxns.json`, `Ag_TID_sim_v3_rxns.json`, `Ag_TID_sim_v4_defects.json` and `Ag_TID_sim_v4_rxns.json`), each made from the version before (v9 from v7, v10 from v8) by `Ag_TID_sim_v<n>_make_problem.m` and run by `Ag_TID_sim_v<n>_run.m` (`Ag_TID_sim_v<n>_stage1.mat`, `_stage2.mat`).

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

### Version 2

The same problem with four changes (`Ag_TID_sim_v2_make_problem.m` writes them into the v1 files and nothing else):
- STH₁ mobility 1e-5 cm²/Vs (v1: 0.01).
- Surface recombination velocities at the Schottky contact: 1e7 cm/s for e⁻, 10 cm/s for h⁺ (unchanged), 1 cm/s for STH₁ (v1: 10, 10, 0).
- Self-trapping h⁺ → STH₁ 1000 times slower: 1e9 s⁻¹. The reverse rate still follows from detailed balance, so detrapping is 1000 times slower too.

**Results** (Python 266 + 2125 steps in 2.4 min; MATLAB in Octave 266 + 2120 steps, the same results within 2e-4 of the pulse):
- The ramp is unchanged: the drift layer is depleted to 3.335 µm at −100 V.
- The holes stay free for ~1 ns (half are trapped by 1 ns, 99 % by 6 ns). In that time the holes in the top ~0.5 µm, where the plasma has pushed the −100 V drop, drift to the contact: 5.6 % of the pulse is within 10 nm of it at 0.4 ns. Most of the charge through the external circuit (6.4 % of the 6.7 %) passes in this first nanosecond.
- The holes at the contact leave into the metal, first as free holes (10 cm/s × p(0), with p(0) up to 4e21 cm⁻³) and then as STH₁ (1 cm/s × STH₁(0), up to 4e21 cm⁻³ in the 1 nm first cell): half by 40 ns, 90 % by 160 ns. In all, 6.7 % of the holes go into the metal (v1: 7.7 %, over ~1-10 s).
- The rest recombine in the plasma as STH₁ + e⁻: 53 % by 10 ns, 92.2 % by 1 µs, 92.7 % in all. The STH₁ left in the depletion layer drift out at 1e-5 cm²/Vs or recombine by ~1 ms; no hole is left in the diode after ~1 ms (v1: ~10 s).
- Electrons do not flow into the Schottky metal despite the 1e7 cm/s velocity: reverse bias keeps them away from the contact (n(0) stays ~1e-3 cm⁻³). The excess electrons are below 1 % of the pulse by ~0.6 µs.
- Limits as in v1. The sheet's exit rate is v × c(0) at the contact node, so it depends on the 1 nm first cell; the free holes at the contact reach ~4e21 cm⁻³, 8 times N_v (5e20 cm⁻³), where the hybrid Boltzmann/Fermi-Dirac statistics are stretched.

### Versions 3-5

- **v3** = v2 with self-trapping back at 1e12 s⁻¹ and STH₁ + e⁻ at σ = 1e-21 cm² (STH₁ mobility 1e-5 cm²/Vs, contact velocities 1e7, 10 and 1 cm/s kept). Python 266 + 2289 steps, Octave 266 + 2284, within 5e-6 of the pulse. The fates are v1's exactly (92.19 % recombine, 7.66 % reach the contact and the metal) and the bulk timeline is v1's slowed 1000 times, because σ and the STH₁ mobility were both cut 1000 times (the electrons follow quasi-statically): half the pairs are gone by 10 µs, 99 % by 0.6 ms, 99.9 % by 4 ms. The swept STH₁ leave into the metal as they arrive (1 cm/s), so no sheet builds up.
- **v4** = v3 with 1e15 cm⁻³ of a midgap acceptor A_mid (0/−1, the level of the v1-v3 donor; σ = 1e-21 cm² for e⁻, 1e-15 cm² for h⁺; no reaction with STH₁) in both layers. Python 266 + 2414 steps, Octave 266 + 2429, within 7e-6 of the pulse. The trap holds at most 9e11 cm⁻² (0.02 % of the pulse) and catches holes at ~1e7 s⁻¹ against self-trapping at 1e12 s⁻¹, so the pulse runs as in v3 (7.70 % into the metal). It leaves 2.7e9 cm⁻² of neutral A⁰ in the top 0.76 µm (up to 90 % of the traps there), where there are no electrons to capture; it is still there at 1e6 s.
- **v5** = v3 with the band-hole velocity at the Schottky contact at 0.1 cm/s. Python 266 + 2297 steps. The same as v3 within 5e-6 of the pulse: with self-trapping at 1e12 s⁻¹ the free holes are ~1e-9 of the STH₁, so the holes leave the diode as STH₁ (1 cm/s) and the band-hole velocity carries almost nothing (8e-7 of the pulse in v3, 8e-9 in v5).
- **v6** = v5 with immobile STH₁ (mobility 0) and no STH₁ exit at the contact. Python 266 + 1388 steps. 97.8 % of the pairs recombine (half by 10 µs, 90 % by 100 µs). 2.2 % of the holes end up in a ~1 nm STH₁ sheet at the contact (1.9e21 cm⁻³): 1.7 % arrive as free holes in the first picosecond, the rest by thermal detrapping and drift of the freed holes (immobile STH₁ still move by multiple trapping). The sheet leaves only as free holes, 0.1 cm/s × p(0) with p/STH₁ = 5.5e-9 from detailed balance: half by 100 s, 90 % by 250 s, 99 % by 630 s.

### Versions 7 and 8: where the ion pairs start

- **v7** = v6 with the STH₁ level at 0.69 eV above E_v (v1-v6: 0.4 eV), the band-hole Schottky velocity at 10 cm/s, the ion pairs added from 10 nm below the contact to the back (changed on Dec 14 at Mike's ask, so the pairs reach through the whole depletion layer; the first version, Dec 13, added them from 1 µm), 0.1 nm contact cells, outputs every 30 s to 1 h, and the Schottky reverse leakage at every output. With the pairs from 10 nm, v7 runs practically as v8: no rise. The post-processed leakage is 3.4e6 A/cm² at 1 ns, 3.0e6 at 1 s, 560 at 60 s, 2.7e-8 at 5 min, 6.2e-10 at 16 min and 1.6e-10 at 1e4 s; the contact field is 11.2 MV/cm at 1 ns, 4.1 at 60 s and 0.72 at 16 min. With the thermionic contact of README_D3RP.md switched on the first minute is the same and the recovery faster (8.0e-10 A/cm² at 5 min, back to the pre-strike 8.3e-12 by 16 min).
- **v7, first version** (pairs from 1 µm, the rest as above): the leakage rises from 2.2e-9 A/cm² at 30 s to 3.46e-8 A/cm² at 16 min (half maximum 10 → 21 min) and falls to 3.3e-11 A/cm² at 1 h (before the strike: 8.25e-12). The trapped-hole cloud (4.9e12 cm⁻², which stays in the diode) moves in from ~1 µm by multiple trapping; as it nears the contact the interface field rises from 1.11e6 to 1.30e6 V/cm and the barrier at the metal Fermi level thins from 10.8 to 9.3 nm; once it lands in a ~0.4 nm layer at the metal its field is confined there and the barrier widens again (11.4 nm at 30 min). The peak time follows the STH₁ level: 11, 16 and 23.5 min at 0.68, 0.69 and 0.70 eV. Pairs starting at the contact (v1-v6) give only an early spike and a decay. In v1-v6 the leakage peaks (~4e6 A/cm²) while the plasma touches the contact and returns to the baseline within ~1 min (v1-v5) or 5-10 min (v6).
- **v8** = v7 with the ion pairs added over the whole 9 µm, from the contact (v7: from 10 nm; its first version: from 1 µm). Python 266 + 1654 steps, Octave 266 + 1668, leakage within 2e-5 of each other. No rise: holes made next to the metal reach it in under 1 ms, 8.1e13 cm⁻² stay in the diode (16× v7), 23 % within 2 nm of the contact at 1 s and the rest at a mean depth of 90 nm, and the field at the contact goes to 11 MV/cm. The computed leakage starts at ~4e6 A/cm² and falls as the rest land (5e4 A/cm² at 30 s, 2.9e-8 at 5 min, 6.8e-10 at 16 min, 3.8e-10 at 1 h, 1.2e-11 at 1e5 s) while the sheet drains (7e13 cm⁻² at 16 min, 5e13 at 1 h). The leakage above ~1 A/cm² is not physical: it is not fed back into the solver (no recombination with the holes, no series resistance) and 11 MV/cm is in the field-emission regime, which the model leaves out. v7 and v8 together show that the slow rise needs the hole cloud to start away from the contact.

### Versions 9 and 10: the current computed self-consistently

v9 (from the new v7) and v10 (from v8) add the self-consistent Schottky barrier current of `D3RP/README_D3RP.md` and change nothing else: velocity saturation of every carrier (electrons v_sat = 1e7 cm/s from Ghosh and Singisetti, J. Appl. Phys. 122, 035702 (2017), doi:10.1063/1.4986174, with β = 2; holes and STH₁ 1e6 cm/s, β = 1; the β values and the hole and STH₁ v_sat are placeholders), the thermionic contact (the e⁻ and h⁺ velocities at the Schottky contact derived from thermionic emission), the tunneling current fed back into the solver, and a 1 Ω series resistance on a 1 cm² device in every stage.

**Results** (stage 2, times from the strike; Python 4571 steps, Octave 4544 for v9; Python 5524, Octave 8722 for v10):
- Just after the strike the coupled current is held near 90 A/cm² by the series resistance (90 V of the 100 V drop across it, about 10 V across the diode) from ~60 ns to ~6 ms.
- Then it falls steadily. v9: 12.0 A/cm² at 0.63 s, 0.70 at 6.3 s, 4.8e-3 at 40 s, 1.3e-8 at 2 min, 9.2e-12 at 6 min and 6.67e-12 from then on. v10 is a little faster: 12.2, 0.55, 6.7e-4, 1.7e-9 and 8.1e-12 at the same times.
- There is no rise minutes after the strike. The STH₁ left in the diode drain from 1.2e13 cm⁻² at 6 s to 2e11 at 6 min and 2.5e10 at 10 min, and the contact field settles at 0.60 MV/cm.
- MATLAB = Python within 0.3 % at the small late currents (step paths differ).
- Solution check warnings in both codes: charge conservation (the known gap at the n⁺ back face), external circuit (0.17 V in the first femtoseconds of the strike) and step rejections (more than half).
