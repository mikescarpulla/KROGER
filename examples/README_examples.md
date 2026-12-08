# KROGER2 examples and checks

Each `E##_*.m` script sets up one problem, runs it and prints `[PASS]`/`[FAIL]` lines with the measured error and its tolerance. Together they test the new solvers and the kinetic models against limits whose answer is known. Run one from the `examples` folder (each script adds the folders it needs, e.g. `..\core`, to the path), or run them all:

```matlab
run_all_examples        % E01-E10, E13-E25 (E17 if the dbt optics package is on the path): about 8 min
run_all_examples(1:21)  % adds the two KROGER.D3RP1D runs, about 4.5 min more
```

The times below are for Octave 8 on one core; MATLAB is usually 2–5× faster.

The Ga2O3 examples (E01–E04) use the Gen-2 Varley database `Ga2O3/Ga2O3_Varley_all_defects_new_092724.mat`.

## What the examples use

The examples have no helpers of their own; they use the same functions as the rest of the code:

| file | what it does |
|---|---|
| `core/KROGER_physical_constants.m` | the physical constants, set in one place |
| `core/report_check.m` | prints one PASS/FAIL line of a check |
| `core/ambient_mu_table.m` | tabulates an ambient chemical-potential function vs T for `KROGER.DK` |
| `Ga2O3/KROGER_Ga2O3_default_conditions.m` | a complete, non-interactive KROGER β-Ga2O3 problem: `KROGER_Set_Ga2O3_Material_Conditions`, O2 at 1 atm (`Ga_O_Ga2O3_chem_potentials_from_conditions`), impurities absent, FD carriers with STH |
| `D3RP/D3RP_Ga2O3_setup.m` | the β-Ga2O3 problem of KROGER.D3RP1D (also used by KROGER.SQ and KROGER.DK): databases and the `D3RP_Ga2O3_Set_*` scripts (also used by `D3RP_Ga2O3_Master_Script`) |
| `CdTe/CdTe_kinetic_setup.m` | the CdTe problem for the kinetic codes: native defects (optionally with the negative-U intermediates), placeholder band and transport parameters, standard reaction network, Te precipitate definition (also used by the CdTe kinetic-SQ script and the KROGER.D3RP1D CdTe example) |

The Ga2O3 chemical potentials need the thermochemistry G functions (G_O2_gv, G_Ga2O3_ls, G_Ga_ls) on the path. They are not distributed with the repository, so the Ga2O3 examples (E01–E06, E11, E13, E20) need them added first (E13 adds a `G_thermo_files` folder next to `core` if there is one).

## The examples

| # | script | what is checked | expected result | time |
|---|---|---|---|---|
| 01 | `E01_EF_solver_bracketed_Newton` | Bracketed Newton for EF against the legacy grid + fzero: undoped, Na = 1e17, a fixed defect with site blocking, and the full quench | \|dEF\| ≤ 4e-14 eV in 3–6 iterations per T. Full quench takes 0.65 s instead of 34 s | 70 s |
| 02 | `E02_fixed_composition_Newton` | Fixed composition: recover a known equilibrium starting from μ = −30 eV. (1) fixed Sn and Fe; (2) host stoichiometry [O] − 1.5[Ga], starting 0.7 eV off; (3) both together | (1) \|dEF\|, \|dμ\| ≤ 5e-14 eV in 3–7 iterations; (2) ≤ 3e-12 eV; (3) ≤ 6e-14 eV in 8 iterations | 2 s |
| 03 | `E03_fixed_composition_fallback_and_feasibility` | Newton limited to 2 iterations, so the nested-bisection fallback runs; the LP feasibility check on a negative total and on a jointly impossible pair of constraints | Fallback recovers to 2.5e-12 eV. Both impossible cases stop with an error message; the feasible variant solves to 6e-14 | 4 s |
| 04 | `E04_vibrational_entropy_fraction` | `vibent_f_S` | f_S = 1 is identical to omitting the field; f_S = 0 is identical to 'Off'; the vibrational term is exactly linear in f_S; EF changes smoothly along f_S = 0, 0.1, …, 1 (largest step 0.031 eV). With the Ga2O3 band edges of Arnab et al. EF at 1500 K has a shallow minimum near f_S = 0.45 (3.297, 3.274, 3.382 eV at f_S = 1, 0.5, 0), so it need not lie between its end values | 1 s |
| 05 | `E05_kinetic_network_at_T` | Re-evaluating a network at a new T against a fresh build (500, 900, 1700 K): every numeric field of the model and of its reactions (rate constants, including the capture of anisotropic diffusers) | Identical (difference 0 over 48 fields), 22 ms instead of 135 ms | 0.5 s |
| 06 | `E06_SQ_limits` | Kinetic SQ in Ga2O3. (A) No sinks, carrier reactions only; (B) sinks 10 nm away, 1273 → 1000 K | (A) family totals conserved to 6e-14; the end state equals the full quench to 3e-10. (B) every mobile species within 1.5e-3 of equilibrium (in ln c); see the note below | 13 s |
| 07 | `E07_precipitate_rates_checks` | Precipitate rates. Detailed balance at equilibrium, conservation of Te units and charge, analytic Jacobian against finite differences | Unit faces 3e-14; conservation 2e-16; Jacobian 2e-7 of the gross turnover | < 1 s |
| 08 | `E08_Te_precipitates_closed_900K` | Closed CdTe crystal quenched 1173 → 900 K, held 1e5 s, with 1e12 cm⁻³ seed precipitates | Te conserved to 2e-9. Te_i falls from 1.4e14 to 7.8e11 cm⁻³, within 3 % of solubility × Gibbs–Thomson (7.6e11). Ostwald ripening: precipitate number 1e12 → 1.7e10, mean radius 8.3 nm | 25 s |
| 09 | `E09_Te_precipitates_on_cooling` | CdTe cooled 1173 → 300 K at 1 K/s: a 2 µm film, and a 2 mm wafer with and without precipitation | Film: Te_i escape (6.7e6 cm⁻³ left), no precipitates. Wafer: Te_i leave equilibrium below 1119 K; 1.9e13 cm⁻³ of Te goes into sub-nm clusters (7.9e12 cm⁻³, r ≈ 0.27 nm), leaving 8.2e13 Te_i instead of 1.0e14 | 110 s |
| 10 | `E10_negative_U_intermediates` | Negative-U intermediates for V_Te and Te_Cd: inserted states, equilibrium, cooling | Adds V_Te⁺¹ (2.187 eV) and Te_Cd⁻¹ (4.245 eV); 39 → 49 reactions. EF unchanged (≤ 2e-7 eV); V_Te total +11 % at 1173 K. On cooling, the V_Te states follow quasi-equilibrium to 1e-6 (without the intermediate they are 15 % off) | 5 s |
| 11 | `E11_D3RP_long_time_vs_KROGER_equilibrium` | KROGER.D3RP1D: a 10 µm (001) Ga2O3 wafer (Sn 1e18) at 1273 K, starting from a full quench from 2073 K and run to 1e7 s. The wafer centre is compared with full and local (fixed-composition) KROGER equilibrium | see the section below | ~2.5 min |
| 12 | `E12_D3RP_CdTe_denuded_zone` | KROGER.D3RP1D with precipitates: a 200 µm CdTe wafer at 900 K for 1000 s with seed precipitates | see the section below | ~2.5 min (MATLAB) |
| 13 | `E13_loop_Ga2O3_pO2_and_Sn` | `KROGER_loop_calculation` over pO₂ (5 values) and the Sn total (3e17 and 3e18 cm⁻³) at 1500–1000 K, with V_Ga, V_Ga–V_O and V_O groups; extraction and export. The checks follow the looped values, so other pO₂ or Sn values can be looped | Arrays [6, num_items, 5, 2]; a loop point equals a direct solve exactly; Sn totals held to 7e-11; V_Ga vs pO₂ and V_Ga(pO₂, T) extracted and exported (text and .mat). Open `KROGER_loop_Ga2O3_pO2_Sn.mat` (in `tempdir`) with `KROGER_loop_viewer` | 20 s |
| 14 | `E14_loop_CdTe_stoichiometry` | `KROGER_loop_calculation` over [Te]/([Te]+[Cd]) = ½ ± 2e-5 at 1173 and 1073 K (fixed-composition Newton) | All points solve; composition held to 4e-16 (the constraint on x is exact, so it holds at any sweep width: 2e-15 for ½ − 2e-5 to ½ + 2e-4). V_Cd rises and V_Te falls with x; the Te-rich composition (x − ½ = 1.0e-5 at 1173 K) lies inside the sweep | 3 s |
| 15 | `E15_precipitate_size_distribution` | Continuous cooling of CdTe with 1e10 cm⁻³ Te seed precipitates (1173 → 900 K at 10 K/s, 2 mm wafer); size distribution from `precips_size_distribution(sol.precips_size_grid, sol.z(:, k))`, exported as a histogram | The histogram sums to the number density and the atoms in precipitates of `KROGER.DK` (exact); number per nm of radius integrates back to the number density; all bins exported | 35 s |
| 16 | `E16_DK_radiation_damage` | `KROGER.DK`: Cd Frenkel pairs (V_Cd²⁻ + Cd_i²⁺) generated in a closed CdTe crystal at 300 K, 1e15 cm⁻³ s⁻¹ for 100 s, then 1e4 s of annealing | Without the source the equilibrium stays put (1e-15). Composition is conserved to 2e-21 of the pairs created; neutral at every output. V_Cd rises from 0.6 to 1.3e10 cm⁻³ and anneals back to 22 cm⁻³ | 2 s |
| 17 | `E17_DK_illumination` | `KROGER.DK` with the dbt optics package: CdTe at 300 K lit for 100 s by 1e12 photons cm⁻² s⁻¹ at 2.0 eV (band-to-band generation and V_Cd, Te_Cd photoionization), then dark for 1e7 s | Generation rate equals `DK_light_rates` (1.6e16 cm⁻³ s⁻¹); steady state under the light (n = p = 1.3e13 cm⁻³, dark 5.4e5); neutral; returns to the dark equilibrium to 2e-8 | 4 s |
| 18 | `E18_DK_implantation` | `KROGER.DK`: 1e17 cm⁻³ Te implanted as Te_i⁰ into closed CdTe at 900 K (1e14 cm⁻³ s⁻¹ for 1000 s) with 1e12 cm⁻³ seed precipitates | Te added = dose to 5e-9; Cd unchanged (8e-16); neutral; all but 2e-6 of the implanted Te ends up in the precipitates (mean radius 9.4 nm) | 50 s |
| 19 | `E19_diffusion_direction_Ga2O3` | Diffusion along a crystallographic direction in monoclinic β-Ga2O3: Miller indices → directions, the 3D capture diffusivity of an anisotropic tensor, the database D along each reference direction, and the isotropic switch; prints D normal to (010) = [010], (001) and (−201) at 1273 and 1373 K | [010] = b exactly; (001) normal 13.83° from c; [102] in the (−201) plane; (001)/(−201) at 50.02° as from the monoclinic formula (difference 0); capture D equals its integral to 2e-16; reference D recovered exactly; 'Off' gives the database D exactly. See the table in `D3RP/README_D3RP.md` | 1 s |
| 20 | `E20_vacancy_diffusion_vs_experiments` | Ga-vacancy and V_Ga–Sn_Ga diffusion in Sn-doped β-Ga2O3 against the experiments the database is calibrated to: Frodason et al.'s pair D normal to (001), and Rock et al.'s vacancy D along [010] (Sn 4e18, 1 atm O2, 1000–1100 °C) as the KROGER-weighted mean over free and Sn-paired V_Ga; repeats the weighted fit of the free-V_Ga b axis (experiment ×2, Lee's ratio ×100) | Pair D equals Frodason's exactly; effective [010] D is 0.69, 1.76, 1.26 × Rock's (25–39 % of the V_Ga free); fitted b prefactor 0.0227 against 0.023 in the database (Lee: 2.84); free V_Ga normal to (001) ≥ 1.5e5 × Rock's | 5 s |
| 21 | `E21_vibrational_entropy_tables` | Per-chargestate formation vibrational entropy tables [T, ΔS_vib (k_B)] on the Ga2O3 D3RP database at 1500 K (fixed μ, no G functions): interpolation and holding; tables equal to the per-atom estimate; 2 k_B added to V_Ga2³⁻; KROGER.EQ against kinetic_equilibrium; 'Off'; a bad table | Two-point table exact (0); tables on a 10 K grid reproduce the estimate to 3e-6 eV, and both equilibria exactly; +2 k_B lowers g by exactly 2kT (2e-15 eV) and moves the −2/−3 level by 0.2585 eV; KROGER.EQ and kinetic_equilibrium agree to 1e-13 with the tables; 'Off' gives 0; decreasing T refused | 5 s |
| 22 | `E22_D3RP_mobile_donor_midgap_contact` | KROGER.D3RP1D on a made-up 2 eV binary AB (`D3RP_hypothetical_AB_*`): p-type 10 µm wafer, 1e16 cm⁻³ immobile acceptors, 0.9e16 cm⁻³ interstitial donors (10 cm²/Vs, site exclusion at 5e22 cm⁻³); left EF pinned at midgap, donors blocked; right ohmic, donors held at 0.9e16; floating | Donors expelled from the depletion region, open-circuit voltage up to −0.65 V, relaxation ~1e3 s (holes must cross the left barrier); steady state = independent Poisson–Boltzmann solve to 4e-9 V and 1.4e-7 relative; X_B conserved to 4e-14; 2.85 % of the donors leave | 2 s |
| 23 | `E23_D3RP1D_TD_mobile_donor` | KROGER.D3RP1D_TD on the E22 wafer: cyclic J-V sweeps 0 → +1 → −1.2 → 0 V at 1, 1e3, 1e6 V/s, with the donors frozen, and without site exclusion; a 0 → +1 V step | Total current continuous to ≤ 6e-10; J = 0 at zero bias; donors in Boltzmann equilibrium at reverse bias (spread 3e-14 kT); donor balance through the right contact to 2e-10; ideality 0.988; at 1 V/s the donors fill 80 % of the interstitial sites at the blocking contact (366 % without site exclusion) and cut J(−1.2 V) from −8.8 (frozen) to −0.44 A/cm² | 30 s |
| 24 | `E24_D3RP1D_TD_light_soaking` | Light soaking of the E22 wafer (1e17 photons cm⁻² s⁻¹, α = 1e4 cm⁻¹, open circuit, 1e3 s); light J-V and 100 kHz C-V with the donors frozen before and after (the ASU stress/measure workflow) | Voc of the J-V equals the open-circuit run to 3e-4 V; C(100 kHz) = quasi-static dQ/dV to 0.5 %; net donor flux vanishes while M_i⁺ and M_i⁰ circulate (5.3e12 cm⁻² s⁻¹); Voc −0.489 → −0.495 V, FF 0.747 → 0.773 | 60 s |
| 25 | `E25_D3RP1D_TD_device_checks` | KROGER.D3RP1D_TD against closed forms on the AB wafer without donors: resistor, series resistance, 10 GHz impedance, Mott–Schottky C-V, Beer–Lambert generation and photoelectron collection, thermionic velocity | J = σV/L to 3e-14; R_s halves J; Z = 1/(G + iωε/L) to 2e-3; Mott–Schottky doping 1.011e16; generation integral exact; collected photoelectrons = exp(−αh₀/2) to 8e-13 | 10 s |

## E11: KROGER.D3RP1D at long times against KROGER equilibrium

Setup: a 10 µm β-Ga2O3 wafer cut on (001), with 1e18 cm⁻³ Sn, pO2 = 1 atm on both faces, 1273 K, anisotropic diffusion and the band edges of the Ga2O3 setup (Eg(0) = 5.1 eV, f = `EcT_fraction` = 0.40). It starts from a full quench from equilibrium at 2073 K in 0.02 atm O2 and runs to 1e7 s (477 steps, 34 of them retried with full Newton, about 2.5 min in Octave). The centre node is compared with three KROGER solves on the same database, carriers and band parameters:

| check | result |
|---|---|
| (a) The centre has stopped changing (3e6 → 1e7 s) | max \|d ln c\| = 5.8e-4 |
| (b) Full equilibrium with the ambient (Sn total fixed): `kinetic_equilibrium` and `KROGER.EQ` (Newton, 10 iterations) | Ec − EF differs by 8e-5 eV, and the families outside the O-vacancy families by up to 2.2e-3 in ln c (tolerances 2e-3 eV and 5e-2). The two KROGER solvers agree with each other to 5e-13 |
| (c) Local equilibrium at the centre's own Ga, O and Sn totals: `KROGER.EQ`, fixed-composition Newton (19 iterations) | Ec − EF agrees to 5e-7 eV; every species except O_i, V_O2 and V_O3 agrees to 1.6e-5 in ln c. μ_Ga equals the ambient value; μ_O is 0.37 eV lower |

**The anneal compensates the wafer.** With f = 0.40 the V_Ga are suppressed at 2073 K, so the quenched wafer starts with 1.6e15 cm⁻³ V_Ga and n ≈ [Sn] (Ec − EF = 0.49 eV). At 1273 K in O2 the equilibrium is 3.3e17 cm⁻³ V_Ga in all forms (free V_Ga1,ic 1.7e17, V_Ga–Sn_Ga pairs 1.5e17), which compensates two thirds of the Sn. The V_Ga diffuse in from both faces and reach it at the centre (Ec − EF = 1.05 eV); the Ga they replace leaves through the surfaces, which advance 0.04 nm. (With f = 0 the quench already started with ~1.3e18 V_Ga, near full compensation, and the anneal changed little.)

**The remaining O vacancies.** Of the O vacancies quenched in from 2073 K, 2.1e15 cm⁻³ remain at the centre, bound in the immobile V_Ga1,ib–V_O1 complex (30 times its 7.2e13 ambient equilibrium); free V_O1 is 30 times its ambient value. O_i fill the O vacancy of the complex directly, O_i + V_Ga1,ib–V_O1 ⇌ V_Ga1,ib (a `complex_frenkel` reaction, ΔG −2.5 to −8 eV), but they are scarce: in equilibrium with 1 atm O₂ in this n-type wafer there are only ~4e7 cm⁻³ O_i, mostly O_i²⁻, and the negative complex repels them (Coulomb factor ~3e-4 at r_c for 2−/2−). The O_i that diffuse in are used up near the surface, so a healed layer grows from each face, limited by the O_i supply (D·c at the surface). Normal to (001) the O_i diffuse slowly (1.4e-7 cm²/s for O_i⁰, 1.4e-8 for O_i²⁻; fast only along b): the layer is 0.63 µm deep at 1e7 s and would reach the centre after ~6e8 s, which the script prints. In a (010) wafer (`depth_direction = '[010]'`) the O_i move along b (2.7e-4 cm²/s for O_i⁰), and the whole 10 µm wafer heals between 3e4 and 3e6 s, leaving the complex at its 7.2e13 cm⁻³ ambient equilibrium everywhere by 1e7 s. That difference rests on the O_i tensor, whose a* and c prefactors are assumed equal to the b one.

V_O2 and V_O3 stay near their ambient values: they diffuse as fast as V_O1 (1.2e-11 cm²/s, 110 µm in 1e7 s), and their only local reaction partners are the scarce O_i, so local equilibrium with one μ_O for every O site does not apply to them.

**Full-Newton retry.** With these band edges a trace species near the centre (V_O3⁰ at ~1e6 cm⁻³) made the chord iteration cycle between two updates from about 1.6e5 s on, so every few steps failed and the time step collapsed to a few hundred seconds. Newton with a fresh Jacobian at every iteration converges from the same state in two iterations, so `D3RP_transient` now retries a failed chord step once from the predictor with full Newton before it cuts the time step (`full_newton_retries` in the solution).

The run stops at 1e7 s for a practical reason. Past about 1e8 s, KROGER.D3RP1D cannot take steps longer than about 1e7 s. With dt ≥ 1e7 s the chord/Newton iteration diverges even with a fresh Jacobian, so the step is cut back again and again. Reaching the full equilibrium (≥ 1e12 s) would take millions of steps. Global convergence for very long steps needs a residual line search or a switch to a steady-state solve. Not done yet.

## E12: CdTe denuded zone

Setup: a 200 µm CdTe wafer, quenched from equilibrium at 1173 K (Te-rich) and annealed at 900 K for 1000 s, with 1e12 cm⁻³ seed Te precipitates of about 1000 atoms. Mesh 1 nm at the surface growing to 5 µm; precipitate cells N_explicit = 20, bin_ratio 1.5. 490 steps, about 140 s in MATLAB.

| depth (µm) | Te_i (cm⁻³) | precipitates (cm⁻³) | ⟨r⟩ (nm) | Te in precipitates (cm⁻³) |
|---|---|---|---|---|
| 0 | 5.2e11 | 2.3e8 | 1.81 | 1.7e11 |
| 1 | 6.3e11 | 4.6e9 | 1.89 | 3.8e12 |
| 10 | 1.5e12 | 2.8e11 | 2.32 | 4.3e14 |
| 40 | 2.0e12 | 5.3e11 | 2.61 | 1.16e15 |
| 100 (centre) | 2.0e12 | 5.3e11 | 2.61 | 1.16e15 |

The Te_i escape to the surface and the precipitates within about 10 µm dissolve: a denuded zone, with about 7e3 times less Te in precipitates at the surface than in the interior. In the interior the seeds grow and coarsen (1e12 → 5.3e11 cm⁻³, r ≈ 2.6 nm) and take up the excess Te_i. The checks: the surface-to-centre ratio of Te in precipitates (1.5e-4), and that the interior keeps its precipitates. The surface values are at the accuracy floor (`atol_conc` = 1e8 cm⁻³ per species): with `atol_conc` = 1e5 they converge to about 3e8 cm⁻³ precipitates holding 1.9–2.0e11 cm⁻³ Te, for `c_shift` = 1 and 1e3 alike.

## Notes

- **The V_Ga1,ib–V_O1 complex is the slowest part of Ga2O3 equilibration.** It does not diffuse and holds most of the excess O vacancies. In E06(B), with sinks 10 nm away, it keeps its 1273 K content (7.2e13 against 1.1e12 at equilibrium at 1000 K) while every mobile species is at equilibrium. In E11 it is the reservoir that the O interstitials empty from the surfaces, as fast as their low solubility and their diffusion normal to the wafer allow.
- `glp_simplex: unable to recover undefined or non-optimal solution` in E03 (Octave only) is glpk reporting the infeasible LP that the example sets up on purpose.
- Octave prints `lu: function may fail when called with less than 4 output arguments and a sparse input` during KROGER.D3RP1D runs. It does not apply to MATLAB and does not affect the result.
