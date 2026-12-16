# KROGER.DK defect kinetics, KROGER.SQ sequential quenching, and precipitates (KROGER2 core)

The KROGER solvers are a MATLAB package (`core/+KROGER`), called as `KROGER.<name>`:

| Solver | Problem |
|---|---|
| `KROGER.EQ(conditions, defects)` | full equilibrium at each temperature |
| `KROGER.FQ(equilibrium_sol, conditions, defects)` | full quench: defect totals frozen, chargestates and carriers re-equilibrated at the quench T |
| `KROGER.DK(conditions, defects, rxns, precips, dbt_params)` | 0D defect kinetics: time evolution of carriers, chargestates and precipitates from any initial state, with sinks, generation sources and light |
| `KROGER.SQ(conditions, defects, rxns, precips)` | sequential quenching: cooling from equilibrium with the ambient (a DK problem) |

Problems built on DK: SQ (continuous cooling), radiation damage (Frenkel pairs), ion implantation (atoms with their carriers), illumination (electron-hole pairs, trap photoionization), and the relaxation of any initial state (e.g. a quench).

The precipitates (`core/precips_*.m`) are defect clusters with a size distribution. Nucleation, attachment and detachment kinetics apply to each, in DK and in the 1D model `KROGER.D3RP1D`.

The reaction layer that both codes share lives in `core`:

- the database functions `rxns_*.m`;
- the species and network builders `kinetic_species.m`, `kinetic_network.m` and `kinetic_network_at_T.m`;
- the mass-action evaluators `kinetic_reaction_rates.m` and `kinetic_reaction_jacobian.m`;
- `defects_db_load.m`.

| Script | What it shows |
|---|---|
| `KROGER_SQ_Ga2O3_script.m` | 650 µm β-Ga₂O₃ wafer cooled 1273 → 400 K in 1000 s with the D3RP databases; family totals vs T against equilibrium |
| `KROGER_SQ_CdTe_Te_precipitates_script.m` | Te precipitation in CdTe on cooling (1 K/s from 1173 K): 2 mm wafer vs 2 µm film, with and without seed precipitates |
| `E16_DK_radiation_damage.m`, `E17_DK_illumination.m`, `E18_DK_implantation.m` | DK with generation sources and light |
| `../D3RP/D3RP_CdTe_Te_precipitates_example.m` | the same physics in 1D: a precipitate-free (denuded) zone forms near the surfaces during a 900 K anneal |

## 1. KROGER.DK and KROGER.SQ

The SQ idea is that each defect freezes when diffusion to the sinks stops keeping up with the falling temperature. The classic criterion for that is D·t/L² ≈ 1. DK replaces it by integrating the actual kinetics:

- **Local reactions** from the `rxns` database: SRH capture and emission, band-to-band recombination, self-trapping, complex formation and dissociation, Frenkel pairs and relaxations. Rate constants are re-evaluated at every T by `kinetic_network_at_T`, which takes 4 ms. They equal a fresh `kinetic_network` build exactly.
- **Sinks as reactions with the ambient reservoir.** Each mobile chargestate X^q made only of exchangeable elements has a sink reaction

  X^q → (its atoms at μ_ambient(T)) + |q| holes (q > 0) or electrons (q < 0).

  The forward rate is D_X·k²·c_X, and the reverse rate follows by detailed balance with the ambient μ. The sinks therefore also emit. The crystal follows the ambient while D·k²·t ≫ 1 and freezes defect by defect as D·k²·t falls below 1. The criterion ∫D(T(t))·k²dt ≈ 1 generalizes D·t/L².

  The sink strength is k² = π²/L² for a slab of thickness L (`DK_slab_thickness`; the slowest diffusion mode), plus `DK_k2_extra` (e.g. dislocations). Elements given as NaN in `DK_mu` (e.g. Sn) cannot leave. Without `DK_mu` the crystal is closed.

  The density a sink holds, c_b, is limited by the sites N of the defect: c_b' = c_b/(1 + c_b/N), a Langmuir (Fermi-Dirac) occupancy that equals c_b when c_b ≪ N. This matters only far from equilibrium with the ambient (e.g. an n-type wafer in an O-rich ambient, where c_b of V_Ga would otherwise exceed its sites).
- **Generation sources** (`conditions.defect_generation`, the same field the 1D solvers read): species are created at a rate in events cm⁻³ s⁻¹. Each entry is a struct with `name`, `species`, `rate_cm3_s` (one rate, or one per species) and a time table `times_s`, `factors` that scales the rate: linear between the points, held at its end values outside them, and a time listed twice is a step. A 0D run has no depth, so the depth fields of the 1D form are refused. The older `conditions.DK_generation` (built with `DK_generation_source`; zero outside its time range) still works, with a note. Examples:
  - electron-hole pairs `{'e^{-}', 'h^{+}'}`;
  - Frenkel pairs `{'V_{Cd}^{-2}', 'Cd_{i,Te}^{+2}'}`;
  - an implanted atom with its carriers (an event must carry no net charge).
- **Light** (the trap ↔ band optics package `dbt_*.m`, on the path; `dbt_params` is its params struct, e.g. `CdTe/CdTe_dbt_params.m`). For each transition in `DK_optical_transitions` (the occupied and empty chargestates of a trap), DK adds four processes:
  - photoionization to the CB (k_TC);
  - the VB → trap transition (k_VT);
  - and the stimulated reverse of each.

  With `DK_band_to_band = 'On'` it also adds band-to-band generation. Light details:
  - The rates come from the external light only, since the thermal radiative rates are part of the network. They are computed at `DK_light_T` and interpolated in ln k.
  - `light_times_s` and `light_factors` (the fields the 1D solvers read) switch the light on and off: linear between the points and held at the end values. The older `DK_light_time` and `DK_light_intensity` still work, with a note.
  - The trap level is placed so that its ionization energy to the CB equals the KROGER thermal value g(empty) + g(e) − g(occupied), unless the transition gives `EI_TC` or `trap.ET0`.
  - The carriers are a nondegenerate reference: there is no Pauli blocking.
- **Charge conservation.** Every process conserves charge, the sinks and sources included. Neutrality therefore holds without a separate condition, and E_F follows from the electrons.
- **Time integration.** Backward Euler in log variables with Newton iterations. Residuals are scaled by each variable's turnover, and a backtracking line search is used.
  - The step is adaptive: |Δln c| ≤ `DK_dlnc_max` for relevant variables and |ΔT| ≤ `DK_dT_max` per step. Steps stop at every switch time of the sources and the light.
  - Variables below `DK_c_floor` (species), or below `DK_precips_rel_floor` × the total units (precipitate cells), do not control the step.

**DK inputs** (fields of `conditions`; see the header of `core/+KROGER/DK.m`):

- `DK_time`: the run's time span. `T_anneal`, with `T_anneal_times_s` for a history (the fields the 1D solvers read): the temperature, piecewise linear, held at the end values; a single T is isothermal. The older `DK_T` (on the times of `DK_time`) still works with a note, and where given it is used in place of `T_anneal`.
- `DK_mu_T`, `DK_mu`: the ambient μ vs T (`ambient_mu_table`).
- `DK_slab_thickness`, `DK_k2_extra`: the sinks.
- `DK_init`, the starting state, one of:
  - `'equilibrium'` at T(1) (the default);
  - `'fullquench'`: equilibrium at `DK_init_T`, then quenched to T(1);
  - `'user'` with `DK_init_c`.

  `DK_init_precips` gives initial precipitate cells (seeds).
- `defect_generation`; `DK_optical_transitions`, `DK_band_to_band`, `light_times_s`, `light_factors`, `DK_light_T`.
- `DK_t_out`, step and Newton controls.

**SQ inputs** are `SQ_time`, `SQ_T` (the cooling) and `SQ_ambient` (the value of `conditions.ambient_mu_function`, e.g. pO₂ or [μ_Cd μ_Te]), or `SQ_mu_T`/`SQ_mu`. Optional ones are `SQ_slab_thickness`, `SQ_k2_extra`, `SQ_t_out` and `SQ_init_precips`. SQ starts from equilibrium with the ambient at T(1) and runs DK.

**Output** `sol`:

- `sol.c`, `sol.Cfam`, `sol.EF`, `sol.names`, `sol.q` and the element totals at the output times;
- `sol.c_equilibrium` and `sol.EF_equilibrium`, the equilibrium with the ambient at each output T, for comparison;
- `sol.generation_rates`, `sol.light_intensity` and `sol.optical` (the optical rate constants);
- with precipitates: `sol.z` (cells), `sol.precips_number`, `sol.precips_units`, `sol.precips_mean_size`, `sol.precips_mean_radius_nm` and `sol.precips_size_grid`;
- `sol.problem`: `'DK'` or `'SQ'`.

Background doping (N_d, N_a) is not included; dopants are explicit defects.

## 2. Precipitates

A precipitate type is defined with `precips = precips_new(name)` and its fields. Several types form a struct array `precips(1..P)`; each entry is a definition only.

| Field | Meaning |
|---|---|
| `unit_element_names`, `unit_element_counts` | composition of one unit (e.g. `{'Te'}`, 1) |
| `Omega` | volume per unit in the precipitate (cm³) |
| `g_unit_T`, `g_unit` or `g_unit_function` | chemical potential of one unit in the bulk precipitate phase (eV, KROGER μ reference) vs T, as a table or the name of a function g(T) (e.g. a wrapper of the internal G functions) |
| `gamma` | interface free energy (J/m²); `[]` = set by the monomer (below) |
| `E_extra` | optional extra free energy of the explicit sizes 2.. (known small-cluster energies) |
| `attach_names` | defects or chargestates that attach. dm = +unit grows the precipitate (Te_i), dm = −unit shrinks it (e.g. a vacancy of the unit element) |
| `attach_Ea` | extra attachment barrier per entry (eV) |
| `capture_r0`, `nucleation_radius` | capture distance added to the radius; monomer–monomer reaction radius |
| `N_explicit`, `N_max`, `bin_ratio` | size grid |
| `N_sites` | reference density for precipitate concentrations (default 1/Ω) |

**Energetics.** G(N) = N·g_unit(T) + γA₁N^(2/3) + E_extra(N), with A₁ = (36π)^(1/3)Ω^(2/3), in the same energy reference as the defect formation energies.

- A large precipitate is in equilibrium with the defects when the matrix μ of the unit equals g_unit. The solubility limit and its T dependence therefore follow from the defect database; they are not a separate input. In the examples, Te_i at the end of a closed 900 K anneal equals the flat-interface solubility times the Gibbs–Thomson factor of the mean size.
- With `gamma = []`, γA₁ is set equal to the excess free energy of the neutral growth monomer over the bulk phase, so that the capillary expression extrapolates to N = 1 consistently with the database. For Te in CdTe this gives about 0.6 J/m².
- A macroscopic γ used down to N = 2 can make dimers more stable than the monomers they are made of. With γ = 0.15 J/m², an equilibrium state at 1173 K would contain 10¹⁹ cm⁻³ Te dimers.

**Kinetics.**

- **Capture.** A monomer of species i is captured by one precipitate at the rate 4πρ_N·D_i·(1 + ρ_N·k)·e^(−Ea/kT), with ρ_N = (3ΩN/4π)^(1/3) + r₀. This is the Brailsford–Bullough sink strength in the effective medium of all sinks.
  - Here k² = Σ 4πρ_N·C_N·(1 + ρ_N·k) + k²_other, solved as a quadratic (`precips_sink_strength`).
  - Sparse precipitates give the diffusion-limited 4πρ·D. Dense ones approach the travel-distance limit you proposed, D/(L/2)² with L = C^(−1/3).
  - k is lagged in the 0D integrator: it is evaluated at the start of each step. In 1D it is evaluated at the current state, with its derivative left out of the Jacobian.
- **Emission.** Detachment follows by detailed balance with G(N), the monomer's energy and the carriers.
- **Charge.** Precipitates are neutral. The monomer's charge is released as band carriers on attachment (holes for q > 0, electrons for q < 0) and taken back on emission, so charge and atoms are conserved.
- **Nucleation.** Two growth monomers form a dimer. The rate is 4πr_nuc(D_a + D_b)·f_C(q_a, q_b), where the Debye–Smoluchowski factor f_C suppresses like-charged pairs. The reverse rate follows by detailed balance with G(2). Heterogeneous nucleation is represented by seed populations (`DK_init_precips` / `SQ_init_precips`, and `precips_init_cells` in KROGER.D3RP1D).

**Size grid and fluxes.** Sizes 2..`N_explicit` are cells of width 1. Above them, cell widths grow as (`bin_ratio` − 1)·N up to `N_max`. Each cell has one variable, its number density C_k, represented at its centre size. Between cells k and k+1 (spacing h, per-step attachment A and detachment B summed over monomers), the flux of the size-space Fokker–Planck equation is the exponential-fitting (Scharfetter–Gummel) form used for carriers:

- up-flux U = g₁(s)·A·f_k and down-flux D = g₂(s)·B·f_{k+1}, with f = C/W and s = ln(B/A);
- g₁ = h(eˢ − 1)/(e^(hs) − 1) and g₂ = g₁·e^((h−1)s);
- the number of precipitates crossing the face per time is (U − D)/h, and U − D units move per time.

This form has four properties:

- it reduces exactly to the discrete master equation A_N·f_N − B_{N+1}·f_{N+1} for unit cells;
- it preserves detailed balance exactly for any h;
- it keeps every C_k positive;
- it conserves atoms exactly: monomer consumption = units transferred.

Each monomer's share of U and D is its share of A or B.

**Grid design change.** Before building this I proposed a two-moment grouping (number and units per bin) with a linear profile inside each bin, the Golubov scheme. Building it showed that the linear profile goes negative for the steep distributions of the nucleation regime, and those negative values broke convergence. A positive (exponential) two-moment profile was then ill-conditioned for bins that the growth front is just entering. The one-variable cells with the flux above are robust. The trade-off: the mean size inside a wide cell is fixed at its centre, and accuracy is controlled by `bin_ratio`. Unit cells are exact. Wide faces are within about 2 % of detailed balance where the equilibrium distribution changes by a few decades across a cell. Where it falls by tens of decades across one wide cell (an undersaturated crystal, populations below 1e-140 cm^-3), the relative error is of order 1, but those fluxes are negligible.

**Placement.** Precipitates are added to a network with `precips_setup` (structure), `precips_at_T` (tables at T) and `precips_rates` (rates and analytic Jacobian blocks).

- KROGER.DK appends the cell variables to its state.
- `KROGER.D3RP1D(conditions, defects, rxns, precips)` appends them as immobile, neutral pseudo-species at every node (`precips_attach`). They are solved fully coupled with transport and Poisson.

## 3. Validation (GNU Octave 8)

| Test | Result |
|---|---|
| KROGER.SQ, no sinks, only carrier reactions, 1273 → 700 K | defect family totals conserved to 7·10⁻¹⁴; final state equals KROGER full quench at 700 K to 7·10⁻⁶ (E_F to 10⁻⁵ eV) |
| KROGER.SQ, sinks everywhere (L = 10 nm) | follows the equilibrium with the ambient along the cooling path; the only exception is an immobile complex whose dissociation freezes (physical) |
| network at a new T (`kinetic_network_at_T`) vs a fresh build | rate constants, g, N, D identical (0 difference) at 500, 900, 1700 K |
| D3RP Ga₂O₃ regression after moving the reaction layer to core and adding precipitate support | rate constants and the full 1 h anneal bit-identical (517 steps, growth 1.38743904 nm) |
| precipitate rates at equilibrium (CdTe, 900 K, undersaturated) | net/gross flux 10⁻¹⁴ on unit faces, 2·10⁻² on wide faces; monomer rate 10⁻¹⁵ of turnover |
| precipitate Jacobian vs finite differences | z columns 7·10⁻¹³ (exact, linear); ln c columns agree to the FD truncation level |
| units and charge conservation of the rates | 10⁻¹⁶ |
| closed CdTe crystal quenched 1173 → 900 K with 10¹² cm⁻³ seeds | Te (defects + precipitates) conserved to 2·10⁻⁹; Te_i falls from 1.39·10¹⁴ to 7.8·10¹¹ = solubility × Gibbs–Thomson at the mean size (7.6·10¹¹); Ostwald ripening (10¹² → 1.7·10¹⁰ cm⁻³, ⟨n⟩ 10³ → 7·10⁴) |
| CdTe cooled at 1 K/s from 1173 K | 2 µm film: Te_i reaches the surfaces (6.7·10⁶ cm⁻³ left), no precipitates. 2 mm wafer: Te_i frozen at 10¹⁴ without precipitates; with them, sub-nm clusters (7.9·10¹² cm⁻³) take about 19 % of the Te_i |
| 1D CdTe, 200 µm, 900 K, 1000 s, 10¹² cm⁻³ seeds | denuded zone: at the surface Te_i is at the solubility (5.2·10¹¹) and the precipitates have dissolved; beyond about 20 µm the precipitates hold 1.2·10¹⁵ cm⁻³ Te (595 s in Octave) |

## 4. Limitations and next steps

- **0D sinks.** These use the slowest diffusion mode of a slab (π²/L²), so the 0D model assumes uniform depletion. Near-surface profiles need the 1D model.
- **Homogeneous nucleation** with database-consistent energetics is very slow at moderate supersaturation. The barrier is about 5 eV at 900 K for S ≈ 270. Real precipitation in CdTe is likely heterogeneous: use seeds, or give known small-cluster energies in `E_extra`.
- **Not included:** coalescence of precipitates, precipitate charge and image forces, strain energy, and composition changes other than ±1 unit (e.g. Te_Cd attaching to a Te precipitate releases a Cd and is not allowed).
- **1D cost.** The precipitate rates are evaluated node by node, so a 1D run with about 50 cells per node is roughly 5× slower than without precipitates. Vectorizing `precips_rates` over nodes is the obvious next optimization.
- **Placeholders.** All reaction parameters in the examples, the CdTe band parameters, μ_Cd(Te-rich) = −0.9 eV and g_unit = 0 are placeholders. Replace them with the thermochemistry G functions (via `g_unit_function`) and measured or computed values.
- **CdTe databases.** Te_Cd had dm = [0 1] instead of [−1 1] in `CdTe_Intuon_natives.mat`, `CdTe_defects_Intuon_10062025.mat`, `CdTe_defects_database_with_renames.mat`, `CdTe_defects_with_Cl_Intuon_Orellana_10062025.mat` and `Intuon_CdTe_09232024.mat`. This is now fixed in the files (the 12192025 files were already right). The 10062025 Cl file also gives P_AX, As_AX and Sb_AX no Te vacancy (dm lacks the −1 Te that P_Te has). The 12192025 files have [0 −1 … 1] for these AX centers.

## 5. Negative-U centers (charge-state skipping)

A negative-U center skips a charge state in equilibrium, because adding the second carrier is more favorable than the first (U = ε(q−1/q−2) − ε(q/q−1) < 0). Examples in the CdTe databases are V_Te (+2, 0), Te_Cd (0, −2) and Cl_i,T2 (+1, −1). Without the skipped state, no one-carrier capture or emission links the two charge states, so they can only interconvert through other reactions or sinks. In the cooling test this left V_Te up to 15 % off its quasi-equilibrium charge distribution.

The physical path is sequential:

1. capture of the first carrier into the metastable intermediate (e.g. V_Te⁺);
2. then capture (or emission) of the second carrier, faster than re-emission of the first.

`defects_db_insert_intermediates(defects, defect_list, U, degen_elec)` adds that intermediate to the defect database (`'all'` treats every defect with a gap):

- **Energy.** E(q−1) = (E_q + E_{q−2})/2 − U/2, which puts the one-electron levels at ε(q/q−2) ∓ U/2 around the two-electron level from the database. With U < 0 the intermediate is unstable at every E_F; at ε(q/q−2) it lies |U|/2 above both neighbours.
- **Other values.** The electronic degeneracy defaults to 2 (one unpaired electron); everything else is copied from the neighbour. The new rows are flagged `cs_is_placeholder = 1`, and all index fields are rebuilt.
- **Reactions.** `rxns_generate` then creates the ordinary SRH capture/emission links through the intermediate, with detailed balance exact.

This explicit intermediate is the mechanism that a two-carrier rate law would describe implicitly. Eliminating the intermediate in quasi-steady state gives the effective transition rate

J(q→q−2) = (a·c·[X^q] − b·d·[X^{q−2}])/(b + c),

where a and b are the rates into and out of the intermediate on the q side, and c and d those on the q−2 side, each counting electron capture and hole emission. This expression covers the n¹ and n² limits automatically. The implicit solvers handle the short lifetime of the intermediate, so the explicit form is used and needs no new rate law.

**Effect on equilibrium.** The intermediate's own (minority) population appears. In CdTe with U = −0.3 eV, V_Te⁺ is 0.8 % of V_Te at 600 K and 10 % at 1173 K, which changes the V_Te total by up to 11 % (E_F unchanged to 10⁻⁴ eV).

**Kinetics check.** On cooling Cd-rich CdTe from 1173 to 673 K, V_Te then follows its quasi-equilibrium charge distribution exactly. U is a placeholder: use computed values (e.g. from the metastable-configuration energies) when known.
