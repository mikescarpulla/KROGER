# KROGER.D3RP1D — Defect Drift Diffusion Reaction Poisson in 1D (KROGER2 framework)

The solver is `KROGER.D3RP1D` (`core/+KROGER/D3RP1D.m`). This folder (`D3RP/`) holds its helper functions (`D3RP_*.m`), the β-Ga₂O₃ and CdTe setups, databases and scripts; `KROGER.D3RP1D` puts it on the path when it runs.

KROGER.D3RP1D adds a 1D, isothermal, time-dependent simulator to KROGER2, for any material in the KROGER database format; β-Ga₂O₃ and CdTe are worked examples. It tracks point defects (every charge state), electrons, holes and self-trapped holes (STH) across a wafer during an anneal. It reads the KROGER defect database `.mat` format (struct `defects`) and uses the same conventions: formation energies `cs_Eform + q·EF − dm·μ − ΔG_vib`, the 0 K-VBM energy scale, T-dependent bands, and thermochemical μ from KROGER's G functions. The reaction network is read from a reaction database (struct `rxns`), the format started in the development version of KROGER (`SQ_rxns_development`). Poisson's equation is solved fully coupled with every continuity equation.

## Quick start

1. Put this folder on the MATLAB path (it lives inside the KROGER repository).
2. (Optional) rebuild the defect database: `D3RP_Ga2O3_Build_Database.m` reads `..\Ga2O3\Ga2O3_Varley_all_defects_new_092724.mat` and writes `Ga2O3_D3RP_defects_12082026.mat`.
3. (Optional) rebuild or curate the reaction database: `D3RP_Ga2O3_Build_Reactions.m` generates the standard network, lets you edit it (USER EDITS section), and writes `Ga2O3_D3RP_rxns_12082026.mat`.
4. Edit the `D3RP_Ga2O3_Set_*` scripts, then run `D3RP_Ga2O3_Master_Script.m`.
5. Results are saved to `D3RP_Ga2O3_T..._pO2_..._t...s.mat`. The file holds `D3RP_sol` (results), `conditions`, `defects` and `rxns` as separate variables. Plot with `D3RP_plot_results(D3RP_sol, defects, conditions)`, or explore them with `D3RP_results_viewer('<file>.mat')` (see "Results viewer" below).

Pre-built copies of both databases are included.

## Where each quantity lives (single source of truth)

Every input quantity is stored in exactly one place. The code reads it from there when it is needed and never copies it into another struct. Nothing computed during a run is written back into `conditions`, `defects` or `rxns`.

| Struct | Holds | Built by |
|---|---|---|
| `conditions` | constants, T, pO₂, bands, statistics flags, ε, site densities, lattice constants, the electronic-carrier list (`carrier_*` vectors: kinds, levels, DOS ratios, sites, masses, mobilities), geometry (thickness, mesh, crystallographic depth direction), boundary conditions, solver controls, run-time kinetic options | the `Set_*` scripts |
| `defects` | per chargestate: q, E_form, dm, site prefactors, formation vibrational entropy vs T (optional table), D₀, E_m and the direction they refer to, the shape of the diffusion tensor, diffusion mediator. Per defect: complex constituents, relaxation parent | defect DB builder |
| `rxns` | the reaction network and every reaction parameter: σ, k₀, capture radii, barriers (incl. V_Ga relaxation and STH trapping), kb model | reaction DB builder |
| `model` | derived only: species list, g(T), N(T), D(T) (capture, principal axes, along the depth), band edges at T, sparse stoichiometry, rate constants at T | `kinetic_network` (rebuilt for each run, never saved) |
| `D3RP_sol` | results only (profiles, time series, initial state, solver statistics) | `KROGER.D3RP1D` |

Consequences:

- The SRH cross sections and the V_Ga relaxation barrier have moved from the defect database into `rxns`.
- The STH self-trapping barrier is in `rxns`. The STH level (`carrier_dE`, 0.4 eV above E_v) is in `conditions`; the detrapping barrier (0.5 eV) follows by detailed balance.
- `rxns` does not store reaction free energies. With detailed balance they come from the defect database alone. `rxns_print` computes and prints them on demand.
- `D3RP_sol` no longer contains `model`, `conditions` or `mesh` copies. Species names come from `kinetic_species(defects, conditions, conditions.T_anneal)`.
- Inside `conditions`, `EcRef` and `EvT_fraction` are gone; they were copies of `EgRef` and `1 − EcT_fraction`.
- The defect database uses the current KROGER names (`cs_names`, `num_cs`, `cs_q`, `cs_Eform`, `cs_indices_lo/hi`, `cs_tot_prefactor`, `cs_Do`, `cs_Emigration`, ...); no alias fields are written. `defects_db_load` still reads every older naming.

## KROGER.D3RP1D-TD: applied bias, light and currents

`KROGER.D3RP1D_TD` (`core/+KROGER/D3RP1D_TD.m`; "D3RP1D-TD" in the text, the hyphen is not allowed in a MATLAB name) is the time-dependent device version of the solver: the same wafer model (carriers and defects on an equal footing, Scharfetter–Gummel fluxes, reactions with detailed balance, fully coupled Poisson, BDF2 with chord Newton) with a voltage source across the wafer, light, and the currents of every mobile charged species. The Python version is `pykroger.D3RP1D_TD` in pyKROGER.

```matlab
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup();          % made-up 2 eV semiconductor with a mobile donor
conditions.t_out = logspace(-12, 5, 18);
equilibrated = KROGER.D3RP1D(conditions, defects, rxns);
[conditions.bias_times_s, conditions.bias_voltages_V] = D3RP_bias_table_cyclic_sweep(0, [1 -1], 1e3);   % V/s
conditions.t_out = conditions.bias_times_s(2:end);
result = KROGER.D3RP1D_TD(conditions, defects, rxns, equilibrated);
plot(result.currents.V_applied, result.currents.J_total)              % J-V (A/cm2)
```

Conventions: V is the potential of the left contact (x = 0) relative to the right contact; it equals `vR` of D3RP1D, so the floating D3RP1D reports its open-circuit voltage on the same scale. Current densities are along +x (a resistor has J = V/R > 0). The external circuit is V_device = V_source(t) − R_s·J; R_s → ∞ gives the floating wafer of D3RP1D.

| input (`conditions`) | meaning |
|---|---|
| `bias_times_s`, `bias_voltages_V` | piecewise-linear source voltage (a time listed twice is a step); `D3RP_bias_table_cyclic_sweep`, `D3RP_bias_table_steps`, `D3RP_bias_table_staircase` (the I-V schedule of the ASU solver, with the times to read the quasi-steady current) |
| `bias_function` | instead of the table, f(t, conditions) → V; `'sine'` (`bias_sine_offset_V`, `bias_sine_amplitude_V`, `bias_sine_frequency_Hz`) for impedance and C-V |
| `bias_series_resistance_ohm` (required, 0 for none), `device_area_cm2`, `bias_dV_max`, `bias_dt_max_s`, `bias_breakpoints_s` | series resistance of the external circuit in ohm (no default; the old `bias_series_resistance_ohm_cm2` is refused) and device area in cm^2 (1 cm^2 with a warning when absent; the solver uses R_s*area in ohm cm^2, `currents.I_total_A` = area*J); step control |
| `light_photon_flux_cm2_s`, `light_absorption_cm`, `light_side`, `light_reflectance`, `light_times_s`, `light_factors`, `generation_function` | Beer–Lambert pair generation through one face (exact per control volume), intensity protocol (also in D3RP1D: the floating wafer develops its photovoltage) |
| `carrier_surface_velocity_left_cm_s`, `_right_cm_s` | finite surface recombination velocities of the carriers (Robin); `D3RP_thermionic_emission_velocity` gives the Schottky value |
| `frozen_species_names` | species held in place (no transport): device characteristics on a fixed defect configuration |
| `frozen_processes` | slow processes held fixed (`core/kinetic_frozen_processes.m`, off by default): `defect_transport` (no defect moves, so the problem is drift-diffusion-reaction-Poisson, DDRP), `charge_exchange` (no capture or emission at defects, so their charge is fixed, as for a sweep faster than the traps), `defect_reactions` (no complexes or Frenkel pairs form or break up), `reactions` and `species` (names). Each reaction has a kind (`kinetic_reaction_kind.m`: band, charge exchange or defect reaction, in `model.rx.kind`); a frozen run equals the run with those reactions frozen in the rxns database. When every defect is frozen (no transport, no reaction) the run solves only the carriers and the potential, with the defects as fixed charge (drift-diffusion-Poisson, `D3RP_transient_frozen_defects.m`; `reduced_solver = false` keeps every species). Example E27 |
| `steady_state` | true: start from the steady state at the drive of t = 0 (bias and light): the conserved combinations of species (left null space of the stoichiometry, in reduced row echelon form: one law per node for immobile species, one law over the wafer for mobile species with no exchange at the surfaces) are held at their start values; it tries Newton at the full drive, then continuation in the drive, then time integration (a pseudo-transient with a 1 s bias ramp, out to 1e12 s) and a Newton polish (`solver.steady_state_method` 'auto', 'continuation' or 'pseudo-transient'); the run's transient then starts from it; `result.steady_state` says how it was found (`D3RP_steady_state.m`, `D3RP_conservation_laws.m`, `D3RP_row_echelon_form.m`; solver name 1D.SS; off by default). Electronic interface states (`interface_defects`) are unknowns of the steady equations, with the total of each energy bin held, so Newton solves them directly; so are the sheet species of interface reactions (`interfaces`), with each total the reactions conserve (the occupants of a site) held. Examples E28, E43 |
| `site_exclusion_site_types` | lattice-gas statistics: the species on these site types cannot exceed `num_sites` (volume exclusion of mobile ions) |
| `EFs_ref = {'Ev', 'bulk'}` | a different surface Fermi-level reference at each face (pinned left, ohmic right) |
| `EFs_ref = 'equilibrium'` | no pinning (symmetric half wafer): the surface Fermi level is an unknown, solved at every step from equilibrium of the surface with the ambient and zero field at the surface (no surface charge); the initial state is uniform up to the surface; `result.EFs_left_t` holds it at every output time |

Every run of D3RP1D and D3RP1D_TD records the currents: `result.currents` (per accepted step: V, J_total, continuity error, the conduction current and particle flux of every species and the displacement current at the outer faces, the particles transferred through them integrated with the BDF formula) and, per output time, `prof(k).J_species`, `J_displacement`, `J_total`, `flux` at every face. The displacement current uses the BDF formula of the step, so the total current is the same at every face to ~1e-11 of the one-way fluxes. `D3RP_small_signal_impedance`, `D3RP_lockin` and `D3RP_capacitance_voltage` analyse sine runs.

Ideas taken from two device solvers (independent implementations; no code from either is used):

- **Driftfusion** (Calado, Gelmetti, Barnes et al., github.com/barnesgroupICL/Driftfusion, AGPL-3.0): voltage protocols (J-V sweeps, steps, sine for impedance), contact surface recombination velocities, series resistance, current decomposition with the displacement current, volume exclusion of the ions, Beer–Lambert light.
- **The ASU solvers** (Unified Solver and PVRD-FASP: Vasileska, Ringhofer, Brinkman, Sankin, Shaik et al.): carriers and defects treated alike with formation-energy detailed balance (already the D3RP model); separation of the electronic and defect time scales — device characteristics (J-V, C-V) "measured" on a fixed defect configuration between long stress periods; light soaking and bias stress; thermionic-emission contacts. Their MATLAB engine (pvrd_matlab: Gummel loops of a reaction solver, a Scharfetter–Gummel diffusion solver and a Poisson solver, with operator splitting or the full operator, a "DAE" Poisson form that adds the dt-scaled conduction current to stabilize the decoupling, step doubling and halving, staircase I-V schedules from a snapshot of a previous run, light from either face, conservation by projection onto the null space of the stoichiometry) was read as a reference only (no licence is given with it; no code used). Taken: the snapshot/staircase I-V schedule, the stress/measure separation, light from either face. Not taken: the Gummel decoupling, the DAE Poisson and the operator splitting, which a decoupled 2D solver with ~1e6 unknowns needs; in 1D the fully implicit, fully coupled BDF2 used here is L-stable for the stiff reactions (it gives the fast-reaction limit without splitting errors), keeps the discrete current continuous, and its banded LU is cheap; its local error control replaces step doubling. A natural next step from their design: position-dependent material properties (formation energies, site densities, D and ε per node, harmonic means at the faces) for heterostructures and grain boundaries.

Limitations: site exclusion refuses reactions that change the occupancy of a limited site type (they would need site-blocking factors); surface growth is not available with an applied bias; ion layers at a blocking contact near the site density are thinner than the 1 nm first cell (the cap keeps them bounded, their structure is not resolved).

### Schottky reverse leakage (thermionic emission, thermionic-field and field emission)

When `conditions.schottky_tunneling_mass` is set and the left surface Fermi level is referenced to E_c (a Schottky contact at x = 0), every run of D3RP1D and D3RP1D_TD ends by computing the electron current from the metal over and through the barrier at each output time (`D3RP_schottky_leakage_result`, called from `D3RP_finish_result`). It is post-processing; with `schottky_tunneling_feedback` (next section) the tunneled electrons are also fed back into the solver.

- `D3RP_schottky_leakage(x_um, barrier_eV, T, conditions)`: J = (A*T²/kT) ∫ P(E) ln(1 + e^(−E/kT)) dE plus the over-barrier term, with the WKB transmission P(E) through the solver's own E_c(x) − E_F(metal) (the metal Fermi level is `D3RP_sol.E_ref`) plus the image-force term −q/(16πε x). This is the reference model of W. Li, D. Jena and H. G. Xing, J. Appl. Phys. 131, 015702 (2022), https://doi.org/10.1063/5.0070668, applied to the computed barrier, so a barrier narrowed by near-contact charge is seen directly. The integral runs over every electron energy, so it covers thermionic emission (over the barrier), thermionic-field emission (tunneling above the metal Fermi level) and field emission (FE: tunneling from below it, which carries the current above a few MV/cm). The lowest energy is found for each barrier as the one below which the integrand stays under 1e-9 of its peak (searched to −20 eV); `J_FE` is the part from below the metal Fermi level.
- `D3RP_schottky_leakage_closed_form(field_V_cm, barrier_eV, T, conditions)`: their unified TE–TFE closed form for a triangular barrier (β from their Table II; θ written in dimensionless form), from the surface field; NaN above its validity limit E0·√(qφ_B/kT) (~1.6e6 V/cm for m_t = 0.3, φ_B = 1.2 eV). It agrees with the WKB result within 1.1–2.5× from 1e4 to 1.2e6 V/cm. 
- `D3RP_schottky_field_emission_closed_form(field_V_cm, barrier_eV, T, conditions)`: field emission through the image-rounded triangular (Schottky–Nordheim) barrier, the Murphy–Good expression (E. L. Murphy, R. H. Good, Phys. Rev. 102, 1464 (1956), https://doi.org/10.1103/PhysRev.102.1464; after Fowler and Nordheim, Proc. R. Soc. A 119, 173 (1928), https://doi.org/10.1098/rspa.1928.0091) with R. G. Forbes' approximations v(f) ≈ 1 − f + (f/6) ln f and t(f) ≈ 1 + f/9 − (f/18) ln f (Appl. Phys. Lett. 89, 113122 (2006), https://doi.org/10.1063/1.2354582), f = (Δφ_IFL/φ_B)², and the same supply function and masses as the WKB integral: J_FE = (A*/k²) exp(−b v)/c² · πckT/sin(πckT), b = 4√(2m) φ^(3/2)/(3ħqF), c = 2√(2mφ) t/(ħqF). It holds where ckT < 1, which is exactly above the TE–TFE closed form's limit (ckT = 1 there); NaN where ckT > 0.8. The WKB integral is within 0.75–1.1× of it from 3 to 15 MV/cm (m_t = 0.3, φ_B = 1.2 eV, ε_r = 10) and equals the exact triangular-barrier integral within 1 % at 11 MV/cm without image force.
- Inputs (`boundary_conditions` in a problem file): `schottky_tunneling_mass` (m_t/m₀), `schottky_ifl_eps_r` (ε_r for image-force lowering), `schottky_richardson_A_cm2K2` (A*), `schottky_field_depth_nm` (depth over which the surface field is taken for the closed form, default 10).
- Output `D3RP_sol.schottky_leakage`: `t`, `J` (total, A/cm², positive = electrons from the metal), `J_over`, `J_tunnel`, `J_FE` (the part of `J_tunnel` from below the metal Fermi level), `J_closed_form` (TE + TFE up to the Li–Jena–Xing limit, Murphy–Good FE above it, NaN in the gap between), `J_closed_form_FE` (Murphy–Good alone), `field_V_cm`. The results viewer plots it against time ("Schottky reverse leakage vs time").
- Resolve the barrier: use contact cells of ~0.1 nm (`mesh_h0_nm`). In Ag_TID_sim v6 the leakage with 1, 0.3 and 0.1 nm cells agrees within 2× after 60 s and within 10 % after 5 min, but not in the first second, when a sheet of carriers sits on the contact node (whose charge does not enter Poisson's equation there).
- Checks: WKB = exact triangular-barrier result within 1 % (also at 11 MV/cm, where field emission carries > 90 % of the current); low field = thermionic emission with image-force lowering; field emission negligible at 0.3 MV/cm; WKB within 0.75–1.1× of Murphy–Good from 3 to 15 MV/cm; MATLAB = Python to 4e-15; pyKROGER `tests/test_d3rp_schottky.py` (7 tests).
- Without the feedback of the next section: above a few MV/cm the computed current (up to ~1e7 A/cm²) far exceeds what the circuit, the space charge of the injected electrons and the breakdown of the material would allow.

### Self-consistent Schottky barrier current (D3RP1D_TD)

Four switches, all off by default (every earlier problem and test gives the same results), let the current through a Schottky contact at x = 0 be part of the solution instead of a post-processed number. Each is in both codes (pyKROGER module in brackets) and MATLAB = Python to round-off on the same inputs.

- **Velocity saturation** (`D3RP_velocity_saturation_inputs.m`; `pykroger.d3rp.velocity_saturation`). Per carrier, `carrier_vsat_cm_s` (NaN = none) and `carrier_vsat_beta` (≥ 1). The Caughey–Thomas mobility μ(E) = μ0 / (1 + (μ0 E/v_sat)^β)^(1/β), with E the field at each face, scales the carrier's mobility and diffusivity at that face, so the Scharfetter–Gummel flux keeps the Einstein relation and tends to c·v_sat at high field (band and localized carriers alike; the Jacobian has the field derivative). β-Ga₂O₃ values in `D3RP_Ga2O3_velocity_saturation.m`: electrons v_sat = 1e7 cm/s from Ghosh and Singisetti, J. Appl. Phys. 122, 035702 (2017), https://doi.org/10.1063/1.4986174; β = 2 for electrons and v_sat = 1e6 cm/s, β = 1 for holes and STH are placeholders (none is published).
- **Thermionic contact** (`schottky_thermionic_emission_contact = true`; `D3RP_thermionic_contact_*.m`; `pykroger.d3rp.thermionic_contact`). One true/false for both contacts, or a `[left, right]` pair (an interface file's contact transport writes the pair). The band electrons and holes at a Schottky contact where it is on get the Richardson velocity v = A*T²/(qN) (N the solver's effective density of states, A* = `schottky_richardson_A_cm2K2` for band electrons and `schottky_richardson_hole_A_cm2K2` for band holes, otherwise 120.17·m*_th), multiplied by the image-force lowering at the first-cell field (`schottky_ifl_eps_r`). The surface density keeps the unlowered barrier, so there is no current at equilibrium. Their hand-given velocities at that contact must be NaN; a localized carrier keeps an explicit one.
- **Tunneling fed back** (`schottky_tunneling_feedback = true`; `D3RP_schottky_tunneling_source.m`, `D3RP_schottky_tunneling_net.m`; `pykroger.d3rp.schottky_tunneling`). The electrons that tunnel through the computed barrier (the WKB integral of the leakage above, with the backflow of the semiconductor's electrons kept) are added as a generation at their exit points, split between the two nodes of each exit cell, and their current is part of the total current. The full Newton has the dense block of the contact cells (within 200 nm); the energy floor is held fixed within a step. `currents.J_tunneling` and the solution check "tunneling: coupled vs post-processed" compare it with the post-processed leakage at low injection.
- **Series resistance and area** (required for D3RP1D_TD): `bias_series_resistance_ohm` (ohm, 0 for none) and `device_area_cm2` (1 cm² when absent, with a note). With the tunneling fed back, R_s is what keeps the current bounded at a high contact field.
- **Current in the step control** (optional): `conditions.solver.current_step_control = true` adds the total current to the local error control with the absolute tolerance `current_atol_A_cm2` (default 1e-12). It costs ~20 % more steps and makes small currents converge in the step size.
- **Held tunneling floor** (optional): `conditions.solver.tunneling_floor_hold = true` keeps each barrier's energy floor from the step before while the integrand there stays below 1e-6 of its peak and the energy range above it is at most 1.25 times the range above a fresh floor (`D3RP_schottky_tunneling_floor_hold.m`; `pykroger.d3rp.schottky_tunneling.floor_to_hold`). A floor taken afresh moves every energy bin a little between steps, so near a contact with a large gross current the potential jumps at the start of each step by an amount no smaller step removes; at a tight `rtol` the steps then stay small.
- **Smooth tunneling exit** (optional): `conditions.schottky_tunneling_exit_spread = tau` (a number of WKB exponent units, 0 or absent for off; `D3RP_schottky_tunneling_exit_shares.m`; `pykroger.d3rp.schottky_tunneling`). Without it the electrons of each energy appear at the deepest turning point, which jumps when a second hump of the barrier (a pile of mobile charge near the contact) rises through their energy. The source term and the equations then jump, and Newton can cycle about 1e-3 around the jump until the time step collapses. With tau the electrons of an energy bin leave from every forbidden sub-point t with the share w_t = exp(-R_t/tau)(1 - exp(-theta_t/tau))/(1 - exp(-Theta/tau)), where theta_t is the sub-point's part of the WKB exponent, R_t the exponent still ahead of it (deeper in) and Theta = -ln P. The shares add to one, nearly all of them sit at the deepest turning point once the exponent beyond the other sub-points is a few tau, and every share and exit point moves continuously with the barrier; each share sees E_Fn at its own exit. tau -> 0 gives the deepest exit back; tau = 1 spreads the electrons over the last part of the barrier that holds about one e-fold of P. The current through the barrier is unchanged unless the backflow differs between the exits. The Jacobian is exact (checked against finite differences); the source term with it costs 5 to 8 times that of the deepest exit. `examples/E46_tunneling_exit_spread.m` and pyKROGER `tests/test_d3rp_tunneling_feedback.py`: the deepest exit jumps by 14 % of the largest generation as a second hump rises by 1e-6 eV and the spread moves continuously, the derivatives, tau -> 0 and tau = 0, the checker's messages, MATLAB = Python to 3e-13. In the Ag ion strike runs v18 and v20 (December 2026), which stalled at 747 s and 3638 s after the beam, tau = 1 ran both to 1e4 s at the default `newton_floor` (v18: 3 Newton failures in 3617 steps; v20: none after the old stall), with element conservation within 4e-10.

Limits: the n⁺ back face shows a charge-conservation gap in the solution checks (a known feature of the contact cell, not of these terms); the contact field and image-force lowering are taken at the first cell, so use ~0.1 nm contact cells; field emission above ~10 MV/cm is in the WKB integral but series resistance, heating and breakdown are the only limits on it.

### Trap-assisted tunneling and field-enhanced emission (D3RP1D_TD)

Two more switches, both off by default and in both codes (MATLAB = Python to round-off; `pykroger.d3rp.trap_tunneling`). The reactions are named by their `rxns.rxn_names`.

- **Traps that exchange electrons with the metal** (`schottky_trap_tunneling_reactions`, a list of electron captures X + e → X⁻; `D3RP_trap_tunneling_setup.m`, `D3RP_trap_tunneling_terms.m`). A trap within `schottky_trap_tunneling_depth_nm` of the left Schottky contact (default 20 nm) trades electrons with the metal at its own level through the barrier between them, at the rate (metal → trap, cm⁻³ s⁻¹)
  R = M·k_f·N_c·P·[c_X·f_m − c_X⁻·(1 − f_m)],  f_m = a_m/(K + a_m),  a_m = N_c·exp(−(E_c − E_F,metal)/kT),
  with k_f and K = k_b/k_f the reaction's own rate constants (the metal is treated as N_c states at the trap level filled to the metal's Fermi level), M = `schottky_trap_tunneling_coupling` (default 1), the trap level E_T − E_F,metal = (E_c − E_F,metal) + kT·ln(K/N_c), and P the WKB transmission from the metal to the trap's node through the image-force-lowered barrier of the leakage section (same `schottky_tunneling_mass` and `schottky_ifl_eps_r`), over the part of the barrier above E_T. R vanishes when the trap is in equilibrium with the metal, so there is no current at zero bias. The trap and its filled state stay ordinary species: they may be mobile, and their charge is in the Poisson equation, so traps that drift into the barrier both bend it and open the exchange. The electrons cross the faces between the contact and the trap's node and are part of the total current: `currents.J_trap_tunneling` (−e times the electrons from the metal into the traps beyond the contact node: the part of the current that crosses the first face; the traps at the contact node exchange with the metal too, but in a loop with the carriers the contact holds there that crosses no face), `currents.J_trap_tunneling_left` (its share at the first face) and `prof(k).J_trap_tunneling` at the faces. The Newton has the dense block of the nodes within the depth. Needs a Schottky barrier at the left contact (EFs_ref Ec) and contact cells fine enough to put several nodes within the depth (the checker warns below four).
- **Field-enhanced emission and capture** (`trap_field_enhancement_reactions`, captures of a band carrier by a trap; `D3RP_field_enhancement_setup.m`, `D3RP_field_enhancement_factor.m`, `D3RP_hurkx_gamma.m`). The forward and backward rates are both multiplied by 1 + Γ(F) at each node, so detailed balance holds (Hurkx, Klaassen and Knuvers, IEEE Trans. Electron Devices 39, 331 (1992), https://doi.org/10.1109/16.121690):
  Γ = ∫₀^(ΔE/kT) exp(u − K·u^(3/2)) du,  K = (4/3)·sqrt(2·m·(kT)³)/(q·ħ·|F|),
  with ΔE = −kT·ln(K_r/N) the depth of the level from its carrier's band, F the field at the node (central difference), taken as F_eff = F²/sqrt(F² + (1 V/cm)²) so that Γ and the Poole-Frenkel lowering are smooth through F = 0 (a hard cut at 1 V/cm made the rates jump by ~3e-4 where the field crosses zero, which stalled Newton; `D3RP_smooth_field.m`) and m `trap_field_enhancement_mass_electron` (default `schottky_tunneling_mass`) or `trap_field_enhancement_mass_hole`. The integral is 8 panels of 16-point Gauss-Legendre placed around the maximum of u − K·u^(3/2), in v = √u, within 1e-13 of the exact integral (the former 1600-interval Simpson rule was good to 2e-7 and took most of the run time of a junction with this switch on). The Jacobian has the field derivative.

Checks: the analytic Jacobian matches central finite differences to 2e-8 of the row maximum in both codes; MATLAB and Python residuals and Jacobians agree to 1e-15; on the AB wafer at −2 V the exchange current is −1.1e-7 A/cm² in both codes (to 1e-12), every solution check passes, and at zero bias it decays to 1e-18 A/cm²; with both lists empty or absent every run is unchanged.

### Image potential of charged species near a Schottky contact (`image_potential_flag`)

Off by default, in both codes (MATLAB = Python; `D3RP_image_potential_*.m`; `pykroger.d3rp.image_potential`). With `conditions.image_potential_flag` `'On'`, every charged species, band carriers and defects alike, feels its image in the metal of each Schottky contact (the left, and the right unless the wafer is symmetric):

  E(x) = −Z²·q/(16π·ε₀·ε_r·max(d, d_c))   (eV),

with Z the species' charge, d the distance from the contact, ε_r = `schottky_ifl_eps_r` (the image-force permittivity of the leakage section) for band carriers and `eps_r` for defects, and d_c = `image_potential_cutoff_nm` (default 0.2 nm, about one lattice plane) the distance below which the classical image no longer grows (Sze and Ng, Physics of Semiconductor Devices, 3rd ed., section 3.2.4, https://doi.org/10.1002/9780470068328; Crowell and Sze, Solid-State Electron. 9, 1035 (1966), https://doi.org/10.1016/0038-1101(66)90127-4).

- The energy enters the band profile (`D3RP_band_profile.m`) as a shift of every species at every node, so it drives the Scharfetter-Gummel fluxes and the backward rates of the reactions exactly like the position-dependent bands of layers. Without layer bands the profile is flat apart from the image. `model.band_profile.image_g` holds the energies (species × nodes).
- **Contacts.** The node at a contact sits in the image well, so the surface concentration of every species the contact exchanges is set with its image energy there (`D3RP_contact_surface_bc.m`), and the flux of a species with a surface velocity is balanced the same way, so equilibrium is unchanged. The thermionic contact keeps its field-based image-force lowering of the emission over the barrier top; the barrier used for the WKB integrals and the frame energies leaves the image out, because those integrals carry their own exact image term.
- **Position-dependent levels.** With a band profile (layer bands, the image or both) the trap levels of trap-assisted tunneling, Hurkx and Poole-Frenkel follow the local shifts of the trap's own charge states at each node (`D3RP_trap_node_shifts.m`, `D3RP_field_enhancement_depths.m`): the level of X/X⁻ moves by the difference of the image energies of X and X⁻, and the electron's own image cancels. These three features now work with layer bands; precipitates, interface states, interface reactions and surface growth still do not (the run stops and names the feature).
- **Size.** The well is deep for multiply charged ions: a charge-3 species in ε_r = 10 at 0.2 nm sits 1.6 eV below the bulk, so mobile ions pile up at the metal. The checker notes the deepest well, warns when d_c is under 0.1 nm (a well that deep makes the Newton ill-conditioned) and refuses insulator layers, interface states, interface reactions and surface growth with the image on.
- **Checks.** A 0.8 eV Schottky diode (N_D 1e16, thermionic contact) at −2 V and −0.5 V gives the thermionic-emission current over the image-lowered barrier within 0.6 % of the formula and of the field-based lowering alone; at zero bias the current is below 6e-4 of the reverse current. The Jacobian matches central finite differences. MATLAB and Python agree to 1e-10 on the potential of that diode, and to 1e-10 on the end currents of the AB wafer at −2 V with trap-assisted tunneling, Hurkx and Poole-Frenkel on (every solution check passes; the element inventory is kept to about 5e-6 while the mobile M_i⁺ fill their image well, against about 1e-7 without the image). Examples: KROGER `examples/E38_image_potential.m`, pyKROGER `tests/test_d3rp_image_potential.py`.

### Band-to-band tunneling (D3RP1D_TD)

Off by default, in both codes (MATLAB = Python to round-off; `pykroger.d3rp.band_to_band_tunneling`; `D3RP_band_to_band_tunneling_setup.m`, `D3RP_band_to_band_tunneling_rate.m`). The local model of Hurkx, Klaassen and Knuvers (IEEE Trans. Electron Devices 39, 331 (1992), https://doi.org/10.1109/16.121690) removes (or makes) band electron-hole pairs at each node at the net rate

  U = A·|F|^σ·exp(−F₀/|F|)·(np − n_i²)/((n + n_i)(p + n_i))   (cm⁻³ s⁻¹, F in V/cm),

with A = `band_to_band_tunneling_prefactor` (cm⁻³ s⁻¹ (V/cm)^−σ; 0 or missing: off), F₀ = `band_to_band_tunneling_field_V_cm` and σ = `band_to_band_tunneling_power` (default 2). F is the field at the node (central difference, as for the field-enhanced reactions), and n_i² = E_b/k_f of the band electron and hole's band_to_band reaction (gen.B_rad > 0 in `rxns_generate`), so it follows the local bands, the degeneracy and the temperature. The fraction is 0 in equilibrium and −1 where both carriers are below n_i, as in a depleted junction. In a wide-gap material n_i is tiny and the carriers that the tunneling makes exceed it, so the local model then cuts its own generation; it is meant for gaps where n_i is well above them.

Checks: the analytic Jacobian matches central finite differences to 1e-9 of the row maximum; in a 1 eV p+/n+ junction (1e18 each side) the reverse current at −1 to −6 V is within 1–2.5 % of the depletion-approximation integral q·ε(1/N_A + 1/N_D)∫A F^σ e^(−F₀/F) dF; MATLAB and Python agree to 9e-16 V in ψ and 3e-7 in J at −5 V; equilibrium is unchanged.

### Barriers for either carrier at either contact (`conditions.schottky_barriers`)

The barrier physics above (WKB leakage, the coupled tunneling, the thermionic contact and the trap exchange) is one barrier package (`D3RP_barrier_*.m`; `pykroger.d3rp.barrier`), written once for a band carrier facing a metal. `schottky_barriers` lists the barriers a run has: `'left electron'`, `'left hole'`, `'right electron'` or `'right hole'` (default `'left electron'`, so every earlier problem is unchanged; MATLAB results are bit-identical to the previous release and pyKROGER reproduces all 319 output arrays of its regression cases exactly).

- **Frame.** Each mechanism works in the barrier's own frame: positions from the contact into the semiconductor (at the right contact the nodes in reverse order), energies from the contact's metal Fermi level in the carrier's own direction, so the barrier s·(E_band − kT·φ − E_F,metal) is positive for holes too (s = +1 electrons, −1 holes). A hole barrier is an electron barrier with the energies mirrored; a right barrier is a left barrier with x mirrored. The right metal's Fermi level includes the floating potential, which gets its column in the Newton.
- **Constants.** Electrons: `schottky_tunneling_mass`, `schottky_richardson_A_cm2K2`. Holes: `schottky_tunneling_mass_hole`, `schottky_richardson_hole_A_cm2K2`. Both: `schottky_ifl_eps_r`. Without a given A*, A* = 120.17·m*_th (also for the thermionic contact, which now uses the hole value for band holes). The Hurkx hole mass falls back to `schottky_tunneling_mass_hole` when `trap_field_enhancement_mass_hole` is absent. Physical constants are SI 2019 values in one place (`D3RP_si_constants.m`; `pykroger.d3rp.constants`); the KROGER core still uses its own CODATA 2010 values.
- **Traps.** `schottky_trap_tunneling_reactions` may hold electron and hole captures; each barrier takes the captures of its own carrier, and the checker stops a capture with no barrier for its carrier.
- **Outputs.** `currents.J_tunneling` and `currents.J_trap_tunneling` are the sums over barriers as charge currents along +x; `J_tunneling_right` and `J_trap_tunneling_right` (with a right barrier) are the shares at the last face. With `schottky_barriers` set, `currents.tunneling_barriers` names the barriers and `J_tunneling_from_metal`, `J_tunneling_forward_from_metal` (steps × barriers) give e times the carriers from each metal. `D3RP_sol.schottky_leakage_barriers` holds the post-processed leakage of every named barrier in its own frame.
- **Checks.** Mirroring the AB wafer (a right electron barrier at +2 V) gives the left-barrier results: tunneling current 6.5275053901e-8 A/cm², trap exchange 1.0886477141e-7 A/cm² in MATLAB and Python, every solution check passing. With a right electron barrier and a left hole barrier at once (and each alone), MATLAB and Python agree to 1e-12 over the first ~250 steps; later the two step controllers take slightly different steps, and the values at 1 µs differ by up to 1.2e-5, the time-integration tolerance (the same divergence noted under Validation for the anneal). pyKROGER `tests/test_d3rp_barrier.py` (11 tests).

### Defects on contacts and on interfaces between layers (`conditions.interface_defects`)

Electronic states as sheet densities, at the left contact, at the back face (the right face of a full wafer) or on a boundary between two layers (D3RP1D_TD only; `D3RP_interface_states_*.m`; `pykroger.d3rp.interface_states`). Off when the field is absent or empty. `conditions.interface_defects` is a struct array or cell array, one entry per set of states:

| field | meaning |
|---|---|
| `name` | label |
| `location` | `'left'` (the left contact), `'right'` (the back face) or a layer boundary k (between layers k and k+1) |
| `kind` | `'amphoteric'` (+1, 0, −1 with levels E(+/0) and E(0/−) = E(+/0) + U), `'donor'` (+1, 0) or `'acceptor'` (0, −1) |
| `sheet_density_cm2` or `density_per_eV_cm2` | exactly one: a sheet density spread over the bins, or a density per eV over the width |
| `neutral_level_below_Ec_eV`, `U_eV` | amphoteric: the neutral level (eV below E_c) and the correlation energy; at a Schottky contact (either face) the neutral level defaults to that contact's barrier, so at equilibrium the states are neutral and pin E_F there |
| `center_below_Ec_eV` | donor or acceptor: the centre of the levels |
| `width_eV`, `bins` | the energy range, cut into equal bins (default 30); amphoteric default width: as wide as the gap allows around the levels |
| `capture_carriers`, `capture_cross_section_cm2`, `capture_coefficient_cm3_s` | per capture carrier one of the two (NaN for the other): a cross section for band carriers (× thermal velocity), a coefficient for localized carriers (STH) |
| `metal_exchange_rate_s` | at either contact: exchange of the states with the metal Fermi level of that contact (s⁻¹, default 0) |
| `interfacial_layer_nm`, `interfacial_layer_eps_r` | left contact only, with a Schottky barrier: an interfacial layer between the metal and the semiconductor |

- **Unknowns and rates.** The densities of each charge state of each bin are unknowns, stored as ln(n + c0) after the node unknowns, with each bin's total conserved. Capture and emission follow detailed balance against the band references of the bulk defects (degeneracy factors 1, the same capture inputs at every transition of an entry); their net rates are sources of the carriers at the node (per control-volume width) and the trapped charge enters Poisson's equation at that node.
- **At the contact.** Without an interfacial layer the barrier is held fixed, so charge in contact states has no electrostatic effect: the states act as a capture and recombination path only. With the layer, Gauss's law across it replaces the fixed potential, ψ(0) is solved, and the barrier moves with the trapped charge (Bardeen: Δφ_B = q ΔQ δ/ε_i). The metal potential is set at the start so the starting barrier is the given one (a run from a previous result takes it, and the state densities, from `start.interface_states`). The contact surface densities follow ψ(0) (non-degenerate), so the thermionic contact and the tunneling see the moving barrier. The barrier also moves with the reverse-bias field and with mobile ions piled up at the contact.
- **At the back face.** States at `'right'` sit on the last node and work as at the left contact without an interfacial layer (which stays left-only): the potential there is held, so their charge acts through capture and emission only. The metal of the right contact has its Fermi level at E_ref + kBT vR, so the metal exchange of the states there follows the device voltage (its Jacobian has a column for vR). `examples/E44_back_face_interfaces.m` turns a diode round and checks that states and a dipole at the back face give the mirror image of the same states and dipole at the front.
- **Outputs.** `D3RP_sol.interface_states`: `names`, `node`, `x_um`, `kind`, `depths_eV`, `bin_density_cm2`, `density_cm2` (every unknown at every output time), `charge_C_cm2` (per entry), `barrier_eV` (E_c(0) − E_F,metal), `phi_metal`, `metal_EF_eV`, `has_interfacial_layer`. The charge of states inside the wafer counts in `Q_bulk` and `Q_total`. The results viewer plots "Interface state charge vs time" and "Left contact barrier vs time" (pyKROGER `plots.plot_interface_states`).
- **Checks.** Problem checker: see below. Solution checks: the sheet charge counts in charge balance, charge conservation and the Poisson residual of its node; with an interfacial layer ψ(0) is free in the contact check. The detailed-balance check does not include the interface transitions.
- **Validation** (pyKROGER `tests/test_d3rp_interface_states.py`, 21 tests): neutral and at rest at equilibrium; one level = the Shockley–Read–Hall steady state; the Bardeen shift; Jacobian against finite differences (< 1e-5); MATLAB (Octave) = Python reference values (barrier and charge to 1e-10 at −2 V with a layer, trapped charge to 12 digits with boundary states at +2 V); empty entries give the same run as none.
- Not included: mobile chemical species at interfaces; an interfacial layer at the right face; D3RP1D (anneal) runs; surface growth.

### Interfaces with sheet species and reactions (`conditions.interfaces`)

Chemical species held on a face or on a boundary between two layers as sheet densities, made and removed by reactions with the bulk species at that face (or on either side of that boundary), the band carriers there, and the reservoir beyond it (the metal of a contact or the ambient) (D3RP1D_TD only; `D3RP_interface_reactions_*.m`; `pykroger.d3rp.interface_reactions`). Off when the field is absent or empty, so every earlier problem gives the same run. `conditions.interfaces` is a cell or struct array, one entry per interface; a problem stage may also hold `interfaces`, from that stage on (a stage that starts from one without them starts the sheet species at their initial densities).

- **Entry fields.** `name`; `location` (`'left'`, `'right'` or a layer boundary k, between layers k and k+1); `reservoir` (`'metal'`, `'ambient'` or `'none'`; `'none'` between layers); `sites` (each `name`, `density_cm2`); `sheet_species` (each `name`, `charge`, `site`, `elements` (a struct of atom counts), `standard_energy_eV`, `initial_cm2`, and for an interface dipole `dipole_separation_nm`, `dipole_charge_e`, `dipole_eps_r`); `reactions`; optional `metal_mu_eV`, `interfacial_layer_nm`, `interfacial_layer_eps_r`, and between layers `blocked_species`.
- **Reactions.** Each names its reactants and products by place: `X@face` (a bulk species at the face node), `S@sheet` (a sheet species, or a site name for an empty site), `e^{-}@metal` and `h^{+}@metal` (left face only), `El@metal` or `El@ambient` (an element of the reservoir), `e^{-}@face`, `h^{+}@face` (band carriers at the face). Between two layers `X@face` is replaced by `X@front` (the last node of the front layer) and `X@back` (the first node of the back layer). `reactant_stoichiometry` and `product_stoichiometry` give counts other than 1. `rate_type`: `velocity` (k0 in cm/s, divided by the site density for each sheet or site reactant; exactly one bulk reactant), `arrhenius` (k0 exp(−Ea/kT)), `SRH` (k0 = cross section in cm2, times the thermal velocity of the band carrier). `kb_mode`: `DetailedBalance` (default; the back rate from the standard energies) or `irreversible`.
- **Electrostatics.** Sheet charge enters Gauss's law at the face node. With no interfacial layer the contact potential is held, so charge alone does not move the barrier; with a layer the barrier moves (Bardeen). A sheet species with a dipole adds a potential step q·q_d·n·d/(ε0 ε_r) across its face, at either face. The sign is the same at both: d > 0 puts the positive ends toward +x, and the potential is higher on the side of the positive ends. At the left contact d > 0 lowers the Schottky barrier by the step (with or without a layer); at the right face d > 0 raises the barrier there, ψ at the last node is the contact value minus the step, and the surface densities of the right face follow it (c_s = c_R e^{q·step/kBT}, non-degenerate).
- **Checks.** The problem checker (`D3RP_problem_check_interfaces.m`, `problem_check._check_interfaces`) checks every field and that every reaction balances atoms, sites and charge (it names the element, site or charge that does not), and warns on an irreversible reaction. The run adds the sheet element totals to the element totals, so the fixed-element checks include the atoms on the face.
- **Outputs.** `D3RP_sol.interface_states` adds `sheet_species_names`, `sheet_species_density_cm2`, `sheet_element_totals_cm2`, `dipole_step_V` (the step across the left contact, semiconductor minus metal) and `dipole_step_right_V` (across the right face, outside minus semiconductor).
- **Validation.** `examples/E29_interface_reactions.m` (7 checks) and pyKROGER `tests/test_d3rp_interface_reactions.py` (15 tests): the checker accepts balanced reactions and names unbalanced ones; atoms are conserved between the bulk and the face; the dipole step equals q n d/(ε0 ε_r) and lowers the barrier by it; Jacobian against finite differences; MATLAB (Octave) = Python to about 1e-10 on the AB wafer at −2 V. `problems/Ag_TID_sim/Ag_TID_sim_v12` and `_v13` use it (Ga interstitials taken at the Schottky contact as interface states, or as dipoles).
- **Between two layers.** Each term takes the bands and the database of its own side, so a trap that exchanges holes with the front layer, the back layer or both reaches the same equilibrium. `blocked_species` lists bulk species whose drift and diffusion across the boundary face are switched off, so they cross only by the entry's reactions (a velocity reaction `X@front -> X@back` sets the rate; species with mediated diffusion cannot be blocked). What the reactions carry across is added to that face's flux in the results, so the currents stay continuous. Dipole sheet species (a dipole between layers belongs in an interface file), carriers at the metal and the image potential are refused there; with blocked species the steady state uses pseudo-transient time integration. `examples/E45_layer_boundary_interfaces.m` and pyKROGER `tests/test_d3rp_layer_boundary_interfaces.py` (16 tests): the same equilibrium from either side, fast crossing as drift and diffusion, slow crossing keeps each layer's amount, continuous currents, the checker's messages, interface files on a boundary, MATLAB = Python to 5e-10.
- Not included yet: tunneling through internal barriers, surface growth.

### Run checks: before (problem checker) and after (solution checks)

**Before every run** of D3RP1D and D3RP1D_TD, and every stage of `D3RP_problem_run` (`D3RP_problem_check_stages`), `D3RP_problem_check.m` (pyKROGER `problem_check.check_conditions`, the same messages) looks for conflicts in the conditions and returns three lists:
- **errors** stop the run with one message that lists every problem and how to fix it: missing temperature, thickness, mesh controls, output times or bias; lengths of per-carrier and per-species fields; signs and order (e.g. a negative layer thickness or reaction rate, output or bias times that decrease, a mesh ratio below 1); unknown names; a Schottky barrier outside the gap; series resistance and area (missing or negative R_s, area ≤ 0, the old `bias_series_resistance_ohm_cm2`); the thermionic contact (a hand-given band velocity at the contact, missing ε_r or thermal mass); the current step control and tunneling feedback switches and their inputs; velocity saturation (v_sat ≤ 0, no β ≥ 1); reaction modes (Eb_attempt without kb_k0, delta_G without delta_G, DetailedBalance with a delta_G); interface defects (each rule of the table above, levels outside the gap, the solver, surface growth, a free surface Fermi level).
- **warnings** are printed and the user is asked whether to go on (`accept_warnings` in the run options goes on without asking; a run that cannot ask stops): e.g. contact cells coarser than 0.2 nm or a tenth of the Debye length when the leakage is computed, an expected field above the breakdown field or one that drives a carrier without v_sat faster than 1e6 cm/s, a temperature outside the band-gap fit, a Richardson constant more than 10 % from 120.17 m*, tunneling feedback with no series resistance, an unknown field of an interface defects entry.
- **notes** are printed only (inputs the solver ignores, defaults used).

**After every run** `D3RP_finish_result` stores a pass/fail table in `D3RP_sol.checks` and prints a summary (failed checks as warnings; the run is never stopped). `D3RP_solution_check(D3RP_sol, conditions, defects, rxns)` re-checks a saved result; the results viewer shows the table ("Post-run checks"). Rows: Poisson residual, charge balance, element conservation, charge conservation, current continuity, face current gap (info), tunneling: coupled vs post-processed, external circuit, contact conditions, concentrations, site occupancy, detailed balance, quasi-Fermi levels, output times, step rejections, Newton failures, positivity retries, device area. The tolerances are set in one place, `D3RP_solution_check_tolerances.m` (pyKROGER `SOLUTION_CHECK_TOLERANCES`).

## Layered wafers (`conditions.layers`)

A wafer can be a stack of layers with the same defects and reactions, each with its own doping and defect totals (and, optionally, its own bands and permittivity), from the front face (x = 0) to the back face. `conditions.layers` is a struct array:

| field | meaning |
|---|---|
| `name` | label |
| `thickness_um` | thickness (µm); the wafer thickness is their sum (leave `conditions.thickness_um` out) |
| `donor_density_cm3`, `acceptor_density_cm3` | ionized donors and acceptors: a fixed, fully ionized background charge N_D − N_A (no dopant species, no freeze-out) |
| `fixed_element_concs` | (optional) totals of `conditions.fixed_element_names` in this layer (default `conditions.fixed_element_concs`); a total of 0 leaves the element out of the layer |
| `electron_affinity_eV`, `band_gap_eV`, `Nc_cm3`, `Nv_cm3`, `eps_r` | (optional) the layer's own bands and permittivity at `conditions.TRef`: one number, or a `[front, back]` pair for a graded layer (linear in depth; Nc and Nv linear in their logarithm). A field left out keeps the material value; an affinity needs the material's own, `conditions.electron_affinity_eV` |
| `insulator_flag` | (optional) `'On'` or `'Off'` (default): the layer is an insulator (section below) |

- Each layer gets its own bulk state (`D3RP_initial_bulk.m`, init modes 'equilibrium' and 'fullquench'), with its fixed doping in the charge balance (`kinetic_equilibrium.m` and `kinetic_fullquench.m` take an optional fixed charge). The layer at the back face is the reference: E_ref is its Fermi level.
- The mesh (`D3RP_mesh.m`) puts a node on every interface and refines there as at a surface. Every control volume carries its layer content (`mesh.layer_weights`) and its averaged fixed doping (`mesh.fixed_charge`, `D3RP_layer_nodes.m`), which enters Poisson's equation in `D3RP_assemble.m`, `D3RP_initial_profile.m` and `D3RP_postprocess.m`.
- The t = 0 state takes each layer's family totals and solves the band bending of the whole stack with a flat Fermi level (built-in potentials at the interfaces included). An ohmic face (`EFs_ref` 'bulk') sits at the bulk Fermi level of its own layer.
- A layered wafer has both faces (no symmetric half wafer) and no surface growth.
- Without `conditions.layers` nothing changes; the runs are bit-identical to those before layers were added. With one layer the results are those of the unlayered wafer, bit for bit.
- The result holds `layer_c_bulk` and `layer_EF_bulk`.

### Position-dependent bands (`D3RP_band_profile.m`)

With any of the band fields in a layer, every node gets its own band edges, densities of states and defect levels (`D3RP_attach_band_profile.m`, right after the mesh). The conduction band follows the affinity, Ec - Ec(material) = -(chi - chi_material) (vacuum level continuous: Anderson, Solid-State Electron. 5, 341 (1962), https://doi.org/10.1016/0038-1101(62)90115-6); the valence band follows it and the gap; every defect level follows the local Ev; the temperature dependence of the material bands carries over to every layer. A node on a layer boundary takes the front layer's values, so an abrupt step lies across the first face of the back layer.

- Each species gets a shift s = dg/kT - d ln N at every node. It enters the Scharfetter-Gummel driving force (+ s_j+1 - s_j) and the backward rate of every reaction (times exp(sum_i S_ir s_i)), so the bulk state of each layer, flat quasi-Fermi levels and detailed balance hold with the local bands. Poisson's equation uses the permittivity of each face.
- `conditions.heterojunction_thermionic_flag` 'On' (default 'Off'): the band carriers cross every layer boundary by thermionic emission, flux v_R*[c_L*exp(-x) - c_R] when the right side is higher for the carrier and v_R*[c_L - c_R*exp(x)] otherwise (x the driving force, v_R = v_th/sqrt(6 pi) = sqrt(kT/2 pi m*); Perlman and Feucht, Solid-State Electron. 7, 911 (1964), https://doi.org/10.1016/0038-1101(64)90070-X). It leaves the equilibrium as it is.
- `conditions.heterojunction_thermionic_boundaries` (a list of boundaries, each the number of layers in front of it; set by `D3RP_interface_conditions.m` for interfaces with thermionic transport): the same, across those boundaries only.
- Trap-assisted tunneling, field-enhanced emission and Poole-Frenkel lowering use the local levels (see the image potential section). Interface states (`conditions.interface_defects`) follow the bands of their node: each depth is measured from the local E_c, and their carriers have the local levels and densities of states. Interface reactions follow the bands and databases of each term's node. Not yet with precipitates, layer databases with interface states, the image potential with interface states or interface reactions, or surface growth: the run stops and names the feature.
- Without the band fields nothing changes. Benchmarks: the heterojunction (Anderson) and graded-gap pages of the pyKROGER docs; MATLAB and Python agree to 1e-15 on the potential and the concentrations of the same heterojunction.

### Insulator layers and MOS capacitors (`insulator_flag`)

A layer with `insulator_flag` `'On'` is an insulator, such as the gate oxide of a MOS capacitor (`D3RP_insulator_nodes.m`, in both codes; `pykroger.d3rp.layers.insulator_nodes`). Give it its own bands and permittivity with the band fields (for SiO₂ on Si about 3.15 eV less affinity, a 9 eV gap and `eps_r` 3.9).

- It holds no species: at its nodes every species row of `D3RP_assemble.m` holds c = 0, and no species crosses a face that touches one of them, so only Poisson's equation is solved there, with the layer's permittivity. Its element totals are 0 (`fixed_element_concs` other than 0 is an error), and its `donor_density_cm3` / `acceptor_density_cm3` is a fixed oxide charge.
- A contact on an insulator is a gate: `EFs_ref` 'Ec' with `EFs_<side>_eV` the height of the insulator's conduction band above the gate's Fermi level sets the potential. No current but the displacement current flows through it, so a steady state has zero current (to round-off).
- A node belongs to a layer as in the band profile: the node on an interface belongs to the front layer. An insulator in front of a semiconductor therefore leaves the semiconductor's surface one mesh step behind the interface, an error first order in `mesh_h0_nm`; an accumulation or inversion layer is a few tenths of a nm thick, so use `mesh_h0_nm` 0.02 to 0.05 for a MOS capacitor.
- In the steady state the electrons of an inversion layer come to equilibrium only through the bulk, which holds n_i²/N_A of them; when that is below about 1e-9 of the inversion layer's density, the exchange is lost in double-precision round-off and the steady state stalls at the onset of inversion (a wide gap). Accumulation and depletion work at any gap; a wide-gap inversion layer forms only by generation, which the transient follows (deep depletion).
- Not yet with precipitates, Schottky tunneling, trap-assisted tunneling, interface states, interface reactions, surface growth or thermionic contacts: the run stops and names the feature. The reduced solver is not used.
- Benchmark: the MOS capacitor page of the pyKROGER docs (surface potential within 0.1 mV in depletion and 3 mV in strong accumulation and inversion of the exact Poisson-Boltzmann relation at `mesh_h0_nm` 0.05, quasi-static C-V, oxide charge shifts the flat-band voltage by q N t²/2ε exactly); MATLAB and Python agree to 1e-11 on the potential and the concentrations.

## Problem definition files (`D3RP_problem_*.m`)

A whole problem can be kept in one plain-text JSON file, edited in any text editor, and loaded and run by MATLAB or by pyKROGER (`pykroger.d3rp.problem`, the same file):

```matlab
problem = D3RP_problem_from_conditions(conditions, stages, 'my_defects.json', 'my_rxns.json', 'name', 'description');
D3RP_problem_save('my_problem.json', problem)          % plain text
[results, stage_conditions, defects, rxns] = D3RP_problem_run('my_problem.json', '', 'my_run');   % saves my_run_stage<k>.mat
D3RP_results_viewer('my_run_stage2.mat')
```

- **Sections.** A problem file (format "KROGER D3RP problem 1") holds `material`, `kinetics`, `layers`, `boundary_conditions`, `initial_conditions`, `mesh`, `solver_settings`, `other` and `stages` (`D3RP_problem_sections.m`). Every field keeps its `conditions` name; the physical constants are not stored.
- **Stages.** These are the time-dependent conditions, run one after the other with KROGER.D3RP1D_TD, each from the last profile of the one before. A stage holds:
  - the bias and light fields of a run (`bias_times_s`, `bias_voltages_V`, `bias_dV_max`, ...), with times from the start of the stage;
  - its output times `output_times_s` (the stage ends at the last one);
  - optionally `add_at_start`: `species`, `concentrations_cm3`, `x_from_um`, `x_to_um`. These concentrations are added to the last profile of the previous stage, e.g. the electron-hole pairs of an ion strike. A face where the species is held at its surface value keeps that value.
- **Databases.** The defect and reaction databases are named by file (.mat or .json), relative to the problem file.
- **Numbers and indices.** NaN, Inf and -Inf are written as the strings "NaN", "Inf" and "-Inf". Index fields (`carrier_site_index`, ...) are 1-based.
- **Functions:**
  - `D3RP_problem_load.m` reads a file;
  - `D3RP_problem_conditions.m` builds the conditions and loads the databases;
  - `D3RP_problem_stage_conditions.m` builds the conditions of one stage;
  - `D3RP_problem_run.m` runs every stage.
- **Example:** `problems/Ag_TID_sim/`.

### Temperature during a stage, and self-heating (`self_heating_flag`)

- **Temperature table.** A stage may set its own temperature: `T_anneal` (one value), or `T_anneal` with `T_anneal_times_s` (a table, piecewise linear; a time listed twice is a step) and `T_anneal_dT_max_K`. `D3RP_problem_run.m` runs it as consecutive pieces, each a KROGER.D3RP1D_TD run at one temperature, with the drive tables cut to each piece (`D3RP_temperature_ramp_*.m`; KROGER `examples/E32_temperature_ramp.m`).
- **Self-heating** (off by default; `D3RP_self_heating_*.m`). With `self_heating_flag = 'On'` the wafer has one uniform temperature T_w from the heat balance with its heat sink, C dT_w/dt = A J V + P_other − (T_w − T_sink)/R_th. The stage fields are `self_heating_thermal_resistance_K_W` (R_th), `self_heating_heat_capacity_J_K` (C), and optionally `self_heating_power_W` (other heat, such as an ion beam: one value, or a table with `self_heating_power_times_s`) and `self_heating_dT_max_K` (default 1 K). T_sink is the stage's temperature (its table or `T_anneal`). A J V is the electrical power delivered to the device (`device_area_cm2`, the total current density, the voltage across the device without the series resistor), all of it counted as heat. That is exact in a steady state; at a change of the bias the charging energy of the device capacitance (about C_device V² at most) is counted too, which moves a real wafer (C of 1e-3 J/K and up) by microkelvins.
- **How it runs.** The temperature is updated between pieces, outside the Newton iteration. Each piece is long enough for T_w to change by about `self_heating_dT_max_K` (at most 4 times the piece before, and cut at the output times and the times of every table), runs at the mean of T_w at its start and its predicted end, and the heat balance is then integrated exactly over it. A piece that changed T_w by more than 1.5 times `self_heating_dT_max_K` is run again at half the length. The next stage starts at the wafer temperature this one ended at if it has self-heating too. Each piece's result holds `result.self_heating` (its times, run temperature, T_w at its ends, electrical power, other power, sink temperature), and `D3RP_self_heating_history.m` gathers them. The conditions of the problem are never changed. A single KROGER.D3RP1D_TD run refuses the fields; `bias_function`, `generation_function` and a steady-state stage cannot be used with it.
- **Checks.** With other power only (zero bias), T_w follows the exact solution of the heat balance to 1e-9, and to 1e-6 after the next stage cools it again; a sink that rises linearly is followed with the exact lag; at −0.5 V forward bias with R_th = 100 K/W the AB wafer settles at T_sink + R_th A J V to 8e-10 (0.88 K, 5 % more current than at T_sink). MATLAB and Python agree to 1e-12 on that temperature and on the end current. Examples: KROGER `examples/E39_self_heating.m`, pyKROGER `tests/test_d3rp_self_heating.py` and the docs page "Self-heating of a forward-biased diode".

Localized carriers can have a drift mobility: a finite `carrier_mu300` gives the diffusivity by the Einstein relation, as for band carriers (`kinetic_species.m`). Use it instead of `carrier_hop_D0`, not together with it.

### Material definition files, and the results record (`D3RP_material_*.m`, `D3RP_problem_run_results.m`)
- **Material files.** A material file is plain-text JSON (format `KROGER material 1`; `D3RP_material_load.m`, `D3RP_material_save.m`): the band fields at `TRef` (`EgRef`, `EvRef`, `NcRef`, `NvRef`) and their temperature dependence (`T_dep_bands_flag`, `Eg0`, `varshini_a`, `varshini_b`, `EcT_fraction`), `electron_affinity_eV`, `eps_r`, the carrier, lattice and site fields, and `name`, `description`, `sources`. A material file names no database: the layers name them, so one material can be run with different databases, and a material file or a material in memory that gives `defect_database` or `reaction_database` is refused. Run settings (`T_anneal`, the statistics flags) stay in the conditions. Ga2O3 ships as `materials/Ga2O3.json`. `D3RP_material_save(path, material)` refuses an existing file unless its third argument is true.
- **Layers that name materials.** Each layer of `conditions.layers` then holds only its name, thickness, mesh, doping and `material`; a graded layer names two materials, `material = {'front', 'back'}` with `grading = 'linear'`. The problem names the files (`material_files`, the 7th argument of `D3RP_problem_from_conditions.m`), or `run_options.materials` passes them in memory (a cell array, one struct, or a struct of structs, keyed by `material.name`).
- **Band offsets.** The offset between two layers comes only from their materials: the conduction band steps by the difference of their electron affinities and the valence band by that plus the difference of their gaps, each at the run temperature. There is no band-offset input, so an offset cannot disagree with the materials. Fixed interface dipoles, when an interface defines them, add their step; the number of dipoles per area and the dipole length are separate inputs (one dipole is one positive and one negative charge), so the step is (number per area) x q x (length) / (eps0 eps_r). The same two materials with different orientations or terminations are different interfaces, each with its own dipoles.
- **How it runs.** The material at the back face of the last semiconductor layer is the reference: its values fill the run conditions, and every other layer gets band fields that make the layer-band machinery give the right offsets at the run temperature (`D3RP_material_conditions.m`, called by `D3RP_problem_run.m` for each piece after its temperature is set). A wafer whose layers all name one material runs bit for bit as the same wafer without material files. The carrier, lattice and site fields are taken from the reference material in every layer; `D3RP_problem_check_materials.m` warns when another layer's material differs in them. `D3RP_build_model.m` refuses layers that name materials until they are resolved.
- **Sweeps in memory.** A sweep changes a value of a material in memory and runs again under the same name, with no file written; `run_options.defects` and `run_options.rxns` vary the databases the same way.
- **The results record.** `D3RP_problem_run_results(problem, folder, save_file, run_options)` runs the problem and returns one struct, format `KROGER D3RP results 1`, holding complete copies of everything the run used: `problem`, `materials` (those the layers used), `defect_database`, `reaction_database` (as in its file, before `rxns_load.m`) and `runs` (each with its `result` and `conditions`). With `save_file` it is also saved as one JSON file, never over an existing file unless `run_options.overwrite` is true; `D3RP_results_load.m` reads it. To repeat the run: `options = struct('accept_warnings', true, 'materials', {old.materials}, 'defects', old.defect_database, 'rxns', old.reaction_database)`, then `D3RP_problem_run_results(old.problem, folder, '', options)`.
- **Checks.** `examples/E40_material_files.m` and pyKROGER `tests/test_d3rp_material_files.py`: files round-trip and are not overwritten; one material runs exactly as without materials; a heterojunction matches the layer band fields; offsets at 500 K with temperature-dependent bands agree between MATLAB and Python to the last digit; graded layers; refusals; the problem runs from files and from memory, and a value changed in memory reaches the run; a run repeated from the loaded record gives identical potentials. pyKROGER docs page "Material files, a heterojunction and the results record".

### A defect and reaction database for each layer (`D3RP_layer_database_*.m`)
- **Naming them.** A layer may name its own databases with `defect_database` and `reaction_database` (file names, as in a problem's `database_files`); a layer that names none uses the problem's databases. Each database is named in one place only, on the layer (or the interface file); a material never names one, so two layers of one material, or two runs of one layer, can use different databases (`D3RP_layer_database_names.m`).
- **The set of databases.** When the layers name databases, `D3RP1D` and `D3RP1D_TD` take, in place of the defects and the rxns, the set `D3RP_layer_database_set(defect_names, defect_databases, reaction_names, reaction_databases)`, which holds every database by its file name; `D3RP_problem_databases.m` builds it from the files, and `D3RP_problem_run.m` and `D3RP_problem_run_results.m` do this for a problem. Without the set the run stops and says so.
- **How it runs.** `D3RP_layer_database_resolve.m` makes one model from the union of the species of all the databases, the reference layer's database first (the last semiconductor layer). In a layer whose database does not hold a species, that species is absent: its nodes are fixed at a negligible concentration and no flux crosses a face that touches them. Where a species has different formation energies or level positions in two databases, the differences enter the position-dependent shifts exactly as band offsets do (`D3RP_layer_database_node_values.m`), and different diffusion constants give a harmonic-mean face value (`D3RP_layer_database_face_diffusion.m`). A reaction acts only in the layers whose reaction database holds it. Each layer's starting bulk state uses its own database and reactions; an element that a layer's species never hold has zero total there.
- **Off by default.** Layers that name no databases run exactly as before.
- **Checks.** `examples/E41_layer_databases.m` and pyKROGER `tests/test_d3rp_layer_databases.py`: one database named on every layer runs bit for bit as no names; an acceptor 0.2 eV deeper in the back layer and a back layer with no donor give the same potentials and concentrations in MATLAB and Python to the last digit; two layers of one material run with two databases, and a material that names a database is refused; refusals. pyKROGER docs example "A defect database for each layer".

### Interface definition files (`D3RP_interface_*.m`)
- **The file.** An interface file is plain-text JSON (format `KROGER interface 1`; `D3RP_interface_load.m`, `D3RP_interface_save.m`, shared with pyKROGER) that describes one specific interface: `name`, `description`, `sources`, `orientation` and `termination` (text that says which interface it is, for example `'(001)'` and `'O-terminated'`), `materials` (`{front side, back side}`: the material names; at a contact the outer side is the metal or the ambient), `dipoles`, `states`, the sheet species fields of a `conditions.interfaces` entry (`sites`, `sheet_species`, `reactions`, `reservoir`, `metal_mu_eV`, and between layers only `blocked_species`) and `transport`. The same two materials with another orientation or termination are another interface, with a file of its own. `D3RP_interface_save(path, interface)` refuses an existing file unless its third argument is true; a bare name is looked up in the `interfaces` folder.
- **No band offset field.** The band offset between two layers is the difference of the electron affinities of their materials plus the step of the interface's fixed dipoles, so the two can never disagree. Each dipole gives `count_cm2` (number of dipoles per area; one dipole is one positive and one negative charge) and `separation_nm` (the distance between its two charges, > 0 with the positive charge toward the back side) as separate inputs, with `charge_e` (default 1) and `eps_r` (default that of the back side). Its step is (count_cm2) q (charge_e) (separation_nm) / (eps0 eps_r): electrons on the side of the positive charges are lower in energy by that step. Two orientations of one pair of materials differ through their dipoles (pyKROGER docs: Interface files gallery page).
- **Where they go.** `conditions.layer_interfaces`, one entry per placed interface: `interface` (the name) and `location`, `'left'` (front contact), `'right'` (back face) or `{front layer name, back layer name}`. The layers must name materials, and the checker requires the materials of each interface to be those of the layers on either side; an interface placed the other way round is used with its dipoles reversed. The interfaces are a variable of their own (a cell array), never stored in the conditions; a script may change their values in memory between runs.
- **How it runs.** `D3RP_interface_conditions(conditions, materials, interfaces)` builds the conditions of a run on top of `D3RP_material_conditions.m`. Between two layers: the states go to `conditions.interface_defects` at that boundary, the dipoles step the electron affinity of every layer on the far side from the reference layer, and with `transport.model` `'thermionic'` (the default; or `'drift_diffusion'`) the band carriers cross by thermionic emission; the sheet species, reactions and blocked species go to one `conditions.interfaces` entry at that boundary (placed the other way round, `X@front` and `X@back` swap). At the front contact: the states go to `conditions.interface_defects` at `'left'`, and the sheet species, reactions and dipoles to one `conditions.interfaces` entry (a fixed dipole is a dipole sheet species with no reactions, all of its sites filled). At the back face: the same at `'right'`, its states as `conditions.interface_defects` and its sheet species, reactions and dipoles as one `conditions.interfaces` entry (a dipole's permittivity defaults to that of the last layer). Every added entry carries `from_interface`, so the next call (another temperature piece) removes it first.
- **Contact transport.** At either contact `transport` says how the carriers cross into the metal. `model = 'thermionic'` (the default when `transport` is given; a Schottky contact only, `EFs_ref` `'Ec'` or `'Ev'` at that side) turns `schottky_thermionic_emission_contact` on at that contact only (a `[left, right]` pair; the switch takes one value for both contacts or such a pair) and sets the shared `schottky_richardson_A_cm2K2`, `schottky_richardson_hole_A_cm2K2` and `schottky_ifl_eps_r` from `richardson_A_cm2K2`, `richardson_hole_A_cm2K2` and `image_force_eps_r`; a localized carrier there takes its velocity from `surface_velocity_cm_s` (NaN for the band carriers). `'equilibrium'` holds the carriers at the contact node at their equilibrium with the metal. `'surface_velocity'` writes `surface_velocity_cm_s` (one per carrier, or one for all) to `carrier_surface_velocity_<side>_cm_s`. Each value has one place: the conditions must not give the same contact's transport too, and a Richardson constant or image-force permittivity is one value for both contacts. The fields it adds are listed in `contact_transport_fields_added` and the switch's earlier value in `contact_transport_switch_before`, so `D3RP_interface_strip.m` undoes them. A contact interface without `transport` keeps the transport of the conditions; the barrier height stays in the conditions (`EFs_left_eV`, `EFs_right_eV`). Problems hold `interface_files` and `layer_interfaces`; `D3RP_problem_run.m` and `D3RP_problem_run_results.m` take the interfaces in memory (`run_options.interfaces`), and the saved files and the results record hold copies of the interfaces used.
- **Off by default.** Without `conditions.layer_interfaces` nothing changes.
- **Checks.** `examples/E42_interface_files.m` and pyKROGER `tests/test_d3rp_interface_files.py`: files round-trip, are not overwritten and refuse a band offset field; dipoles between two layers step the bands exactly as the same change of electron affinity, and reverse when placed the other way round; thermionic transport and states placed by a file run bit for bit as the same physics given in the conditions; contact dipoles, refusals; a problem from files and from memory, with a value changed in memory, and the results record; states at a boundary of zero offset run as on one material; a contact's thermionic, equilibrium or surface-velocity transport from the file gives the same conditions as given by hand; MATLAB and Python agree to 1e-8 on the potentials and the state densities.

## KROGER JSON databases

Defect and reaction databases can be stored as plain-text JSON (format "KROGER JSON 1"): `defects_db_save(file, defects, description)` and `rxns_save(file, rxns, description)` write `.json` (or `.mat`, as before), and `defects_db_load` and `rxns_load` read both.

- **Layout.** The JSON holds the fields and 1-based indices of the `.mat` database: one field per line, matrices one row per line (`kroger_json_write.m`, `kroger_json_read.m`, `defects_db_matrix_fields.m`).
- **Round trip.** Reading back gives the same database bit for bit (the Ga₂O₃ D3RP databases checked).
- **pyKROGER.** It reads and writes the same files (`pykroger.io.save_defects`, `save_rxns`, `load_defects`, `load_rxns`).
- **Spreadsheets.** `defects_db_load` also reads a spreadsheet in the layout of `workflow_helpers/KROGER Defect Database Template.xlsx` (sheets Chargestates and Defects, columns found by their headers; `defects_db_from_xlsx.m`, `defects_db_from_sheets.m`; needs `readcell`, MATLAB R2019a+). Electronic × spin degeneracy becomes `cs_degen_factor_elec`. A chargestate without a charge, dHo or defect ID is refused with its name.

Examples (made-up AB semiconductor, `D3RP_hypothetical_AB_*.m`): `E22` (floating wafer with a midgap-pinned surface, checked against an independent Poisson–Boltzmann solve), `E23` (J-V sweeps at several scan rates, a voltage step, the site cap at the blocking contact), `E24` (light soaking at open circuit, light J-V and C-V before and after with the donors frozen), `E25` (resistor, series resistance, impedance, Mott–Schottky doping, photoelectron collection, thermionic velocity against closed forms). The Python examples with the same numbers give the same results to round-off (same step counts).

## Files

| File | Purpose |
|---|---|
**File names.** `D3RP_<name>` files are the general program, used for any material. `D3RP_<material>_<name>` files are one material's case: its scenario scripts, database builders and ambient (thermochemistry) functions. A new material needs its own `D3RP_<material>_*` files only.

General program:

| file | role |
|---|---|
| `core/+KROGER/D3RP1D.m` | `KROGER.D3RP1D`: runs one anneal: model, initial state, mesh, surfaces, time integration, postprocessing |
| `D3RP_Set_Solver_Defaults.m` | default time-integration and Newton controls |
| `D3RP_constant_ambient_mu.m` | ambient with fixed element chemical potentials (the ambient value is the μ vector) |
| `D3RP_initial_bulk.m` | 0D bulk state at any T: equilibrium, full quench or user totals (used by the anneal and by the QFL engine) |
| `D3RP_surface_bc.m`, `D3RP_mesh.m`, `D3RP_initial_profile.m` | boundary values, mesh, t = 0 state with band bending |
| `D3RP_assemble.m` | residual and analytic Jacobian of the coupled system |
| `D3RP_transient.m` | BDF2/BDF1 time stepping, chord-Newton, error control, growth-element bookkeeping, moving surface |
| `D3RP_report_diffusion.m` | prints the depth direction and the diffusivities of the anisotropic defects at the start of a run |
| KROGER `core`: `defect_vibrational_TdS.m`, `vibrational_entropy_TdS.m`, `defects_db_set_vibrational_entropy.m`, `defects_db_check_vibrational_entropy.m` | T·ΔS_vib of every chargestate: its own table vs T, else the per-atom estimate; storing and checking the tables |
| KROGER `core`: `diffusion_coefficients.m`, `diffusion_capture_coefficient.m`, `crystal_direction_vector.m` | diffusion tensors at T from the database: along the depth direction (fluxes) and for 3D capture (reactions); Miller indices → directions in the crystal frame |
| `D3RP_postprocess.m`, `D3RP_plot_results.m` | band diagrams, quasi-Fermi levels, family totals, local μ, conservation checks |
| `D3RP_results_viewer.m` | the results viewer window (section "Results viewer") |
| `D3RP_viewer_quantities/_items/_default_items/_series/_limits/_plot.m` | what the viewer can plot, the curves of each quantity, their values vs position at one output time, common axis limits, and drawing one plot (one time or many) |
| `D3RP_viewer_save_image.m`, `D3RP_viewer_save_video.m` | a plot as an image file; an animation over the output times as .mp4, .avi or animated .gif |
| `D3RP_reaction_rate_profiles.m` | net and gross reaction rates at every node and output time, recomputed from the stored concentrations (rates are not stored in `D3RP_sol`) |
| `D3RP_qfl_steady_state.m` | quasi-Fermi-level engine: steady-state defect chargestates and self-trapped carriers for given EF_n, EF_p (see below) |
| `core/+KROGER/D3RP1D_TD.m` | `KROGER.D3RP1D_TD` (D3RP1D-TD): applied bias, light, currents (section above) |
| `D3RP_build_model.m`, `D3RP_finish_result.m`, `D3RP_mesh_from_nodes.m` | model and initial bulk state, result bookkeeping and the mesh of a previous run, shared by D3RP1D and D3RP1D_TD |
| `D3RP_site_exclusion_setup/_excess/_coupling/_surface.m` | site exclusion (lattice-gas statistics of limited site types) |
| `D3RP_surface_EF_reference.m`, `D3RP_surface_carrier_velocity.m`, `D3RP_thermionic_emission_velocity.m` | per-face surface Fermi-level reference, carrier surface recombination velocities |
| `D3RP_barrier_make/_list/_names/_parse_name.m`, `D3RP_barrier_frame_nodes/_frame_positions_nm/_frame_energies/_device_faces/_profile_frame.m`, `D3RP_barrier_contact_metal_fermi_level.m`, `D3RP_barrier_constant_fields/_constant_values/_carrier_constants/_tunneling_mass/_thermal_mass/_richardson_constant.m`, `D3RP_barrier_problems.m`, `D3RP_si_constants.m` | the barrier package: a band electron or hole barrier at either contact, its frame and constants, shared by the leakage, coupled tunneling, thermionic contact and trap exchange; SI constants |
| `D3RP_schottky_leakage*.m`, `D3RP_schottky_field_emission_closed_form.m`, `D3RP_schottky_tunneling_source/_net.m`, `D3RP_trap_tunneling_setup/_setups/_terms.m`, `D3RP_field_enhancement_setup/_factor.m`, `D3RP_hurkx_gamma.m`, `D3RP_band_to_band_tunneling_setup/_rate.m`, `D3RP_thermionic_contact_*.m` | barrier mechanisms (sections above) |
| `D3RP_layers.m`, `D3RP_layer_nodes.m`, `D3RP_insulator_nodes.m` | layered wafers: the layers of `conditions.layers`, the layer content and fixed doping of the control volumes, the nodes and faces of insulator layers |
| `D3RP_band_profile.m`, `D3RP_attach_band_profile.m`, `D3RP_layer_band_*.m`, `D3RP_species_shifts.m`, `D3RP_shifted_model.m`, `D3RP_node_*.m`, `D3RP_face_permittivity.m`, `D3RP_contact_model.m`, `D3RP_profile_qe_concentrations.m` | position-dependent bands of a layered wafer |
| `D3RP_problem_sections.m`, `D3RP_problem_from_conditions.m`, `D3RP_problem_save.m`, `D3RP_problem_load.m`, `D3RP_problem_conditions.m`, `D3RP_problem_stage_conditions.m`, `D3RP_problem_run.m` | problem definition files (plain-text JSON) |
| `D3RP_material_*.m`, `D3RP_materials_used.m`, `D3RP_layer_material_names.m`, `D3RP_layers_name_materials.m`, `D3RP_reference_material_name.m`, `D3RP_problem_materials.m`, `D3RP_problem_check_materials.m`, `D3RP_problem_run_results.m`, `D3RP_results_load.m` | material definition files, layers that name materials, and the results record (section above) |
| `D3RP_interface_*.m`, `D3RP_interfaces_used.m`, `D3RP_layers_place_interfaces.m`, `D3RP_problem_interfaces.m` | interface definition files (section above) |
| `D3RP_layer_database_*.m`, `D3RP_layers_name_databases.m`, `D3RP_is_layer_database_set.m`, `D3RP_problem_databases.m`, `core/defects_db_select.m` | a defect and reaction database for each layer (section above) |
| `D3RP_temperature_ramp_*.m`, `D3RP_self_heating_*.m` | a temperature table in a stage, and self-heating of the wafer (section above) |
| `D3RP_bias_settings.m`, `D3RP_bias_voltage.m`, `D3RP_sine_bias.m`, `D3RP_table_value.m`, `D3RP_bias_table_cyclic_sweep.m`, `D3RP_bias_table_steps.m`, `D3RP_bias_table_staircase.m` | voltage protocols |
| `D3RP_light_settings.m`, `D3RP_light_factor.m`, `D3RP_light_cell_generation.m`, `D3RP_has_light.m` | light |
| `D3RP_lockin.m`, `D3RP_small_signal_impedance.m`, `D3RP_capacitance_voltage.m`, `D3RP_contact_charge.m`, `D3RP_jv_light_measurement.m` | impedance, C-V, J-V analysis |
| `D3RP_hypothetical_AB_parameters/_database/_setup/_right_donor_contact/_equilibrium_charge.m` | the made-up AB semiconductor of examples E22-E25 |

β-Ga₂O₃ case:

| file | role |
|---|---|
| `D3RP_Ga2O3_Master_Script.m` | top-level script: constants → databases → conditions → run → save/plot |
| `D3RP_Ga2O3_Set_Material_Conditions.m` | bands (Varshni, Ec/Ev partition), Nc/Nv, statistics flag, ε, masses, mobilities, lattice constants, site densities, STH sites and E_relax |
| `D3RP_Ga2O3_Set_Thermo_Conditions.m` | T_anneal, ambient (pO₂) at each face and its μ function, initial state, fixed Sn |
| `D3RP_Ga2O3_Set_Kinetic_Conditions.m` | defects to simulate, mediated-diffusion switch, anisotropic-diffusion switch |
| `D3RP_Ga2O3_QFL_Master_Script.m`, `D3RP_Ga2O3_Set_QFL_Conditions.m` | quasi-Fermi-level scenario |
| `D3RP_Ga2O3_Set_Geometry_BC.m` | crystallographic depth direction, thickness, mesh, symmetry, surface E_F, surface exchange, surface growth (Ga), output times |
| `D3RP_Ga2O3_Build_Database.m` | builds the defect database (KROGER format plus diffusion fields) |
| `D3RP_Ga2O3_Build_Reactions.m` | builds and curates the reaction database |
| `D3RP_Ga2O3_chem_potentials.m` | μ_O, μ_Ga from G_O2, G_Ga2O3, G_Ga (Ga2O3 thermochemistry) |
| `D3RP_Ga2O3_ambient_mu.m` | the ambient function for an O₂ ambient over Ga₂O₃ (pO₂ → μ vector) |

CdTe case: `D3RP_CdTe_Te_precipitates_example.m` (Te precipitates; placeholder parameters).
| KROGER `core`: `carrier_list.m`, `carrier_concentrations.m`, `carrier_degeneracy.m`, `carrier_lnr_from_eta.m`, `carrier_legacy_totals.m`, `n_Fermi_Dirac.m`, `eta_Fermi_Dirac.m` | shared carrier statistics and Fermi–Dirac functions (also used by KROGER's equilibrium and full-quench solvers); the master and build scripts add `..\core` to the path |
| KROGER `core`: `kroger_json_write.m`, `kroger_json_read.m`, `defects_db_save.m`, `rxns_save.m`, `defects_db_matrix_fields.m`, `defects_db_from_xlsx.m`, `defects_db_from_sheets.m` | KROGER JSON databases and problem files; the database spreadsheet template |
| KROGER `core`: `defects_db_load.m`, `defects_db_new/_add_defect/_finalize.m`, `defects_db_insert_intermediates.m` | load and normalize a defect database (every naming generation → current names), build a kinetic database, insert the metastable intermediates of negative-U centers |
| KROGER `core`: `rxns_new/_add/_finalize/_find/_print/_code/_reserved/_energetics/_load/_generate/_default_sigma.m` | the reaction database (shared with the 0D kinetic SQ) |
| KROGER `core`: `kinetic_species.m`, `kinetic_network.m`, `kinetic_network_at_T.m`, `kinetic_band_params.m`, `kinetic_mediated_reactions.m`, `kinetic_reaction_rates.m`, `kinetic_reaction_jacobian.m`, `kinetic_bernoulli.m` | species at T, reaction network and rate constants at T (and its fast re-evaluation at another T), mass-action rates and their Jacobian |
| KROGER `core`: `kinetic_equilibrium.m`, `kinetic_fullquench.m`, `kinetic_qe_concentrations.m` | KROGER-type bulk equilibrium (fixed totals allowed), full quench, electronic quasi-equilibrium on the network species |
| KROGER `core`: `precips_new/_setup/_at_T/_rates/_sink_strength/_attach/_initial/_face_factors.m` | precipitates (clusters) with size-resolved nucleation, growth and dissolution (see below) |

## Physics

**Formation free energies and temperature.** A chargestate's standard energy is g(T) = E_form − T·ΔS_vib(T) on KROGER's absolute scale (0 = VBM at 0 K); its formation free energy adds q·E_F − Σ dm·μ, a term the vibrational entropy does not touch. The same g is used in KROGER.EQ, KROGER.FQ and the kinetic codes (`core/defect_vibrational_TdS.m`). ΔS_vib(T) = S_vib(lattice with one defect) − S_vib(perfect lattice) is the difference in vibrational entropy that one defect makes. A chargestate's table `cs_formation_vibrational_entropy` ([T (K), ΔS_vib (k_B)], linear interpolation in T, held at the end values outside the table) gives it directly, e.g. from phonon calculations of the defect and perfect supercells. Without a table it is the per-atom estimate: 3 modes of T0 = `vibent_T0` per added atom (−3 for a vacancy) and nothing else (`vib_ent_flag`, scaled by `vibent_f_S`). The band edges move with T: Eg(T) by Varshni, a fraction `EcT_fraction` (f) of the change in the CB. With the per-atom estimate every chargestate of a defect has the same ΔS_vib, so the charge transition levels stay fixed on the absolute scale and move relative to the edges only through f, which acts like a term −q·f·ΔEg(T) common to all defects. Tables let each level move on its own, as calculated vibrational entropies will. The β-Ga₂O₃ setup uses Eg(0) = 5.1 eV and f = 0.40 (Arnab et al., their most likely estimate), with which V_Ga are suppressed above ~1500 K; with f = 0 they would stay near [Sn]/3 at every temperature. `defects_db_set_vibrational_entropy(defects, names, tables)` stores tables in a database (save it afterwards); `examples/E21_vibrational_entropy_tables.m` checks them.

**Species.** Every electronic carrier of the carrier list (default e⁻, h⁺, STH₁, STH₂) and every chargestate of every simulated defect. Each has charge q, prefactor N, standard energy g(T) and diffusivity D. For defects, N = `cs_tot_prefactor` and D = `cs_Do`·exp(−`cs_Emigration`/kT) along the chargestate's reference direction; with anisotropic diffusion on, the tensor follows from it (next paragraph). Band carriers use D = μkT/q (Einstein); localized carriers use a hopping D (default immobile).

**Crystallographic direction and anisotropic diffusion** (`conditions.depth_direction`, `conditions.diffusion_anisotropy_flag`; `core/diffusion_coefficients.m`). The depth coordinate x of the 1D model points along a crystallographic direction, given in Miller notation: `'(hkl)'` is the normal of a wafer cut on (hkl) and `'[uvw]'` a lattice direction. For β-Ga₂O₃ the superlattice experiments diffuse along `'[010]'` (= the (010) normal, along b) and the wafer anneals along `'(001)'` or `'(-201)'`; the Ga₂O₃ setup defaults to `'(001)'`. β-Ga₂O₃ is monoclinic, so the (001) and (−201) normals are not lattice axes: with β = 103.83°, the (001) normal lies 13.83° from c toward a*, and the (−201) normal 36.19° from c toward −a* (the two planes are 50.02° apart).

- **Tensors.** The database gives each diffusion tensor in the orthonormal crystal frame e₁ = a*, e₂ = b, e₃ = c (`core/crystal_direction_vector.m`; the lattice constants are in `conditions`). Its principal values are D_i(T) ∝ P_i·exp(−E_i/kT) (`cs_D_axes_prefactor`, `cs_D_axes_Eact`). The scale comes from `cs_Do`, `cs_Emigration`, which give D along `cs_D_reference_direction` n_ref: D_i = D_ref·s_i/Σ_j n_ref,j²·s_j.
- **Computed diffusivities: absolute values along the reference axis, ratios for the shape.** The master-equation results of Lee, Scarpulla and Ertekin (V_Ga, Ga_i) and of McKnight, Lee and Ertekin (O_i) are isolated-defect diffusivities: the diffusivity of one defect over its hop network, without a defect concentration (their self-diffusivities, which carry one, are separate quantities). Their values along the reference axis give D₀ and E_m in the database, and their ratios between directions at the same T give the tensor shape. KROGER computes the concentrations (with vibrational entropy, the Fermi level and the ambient). With the 'Quantum' per-atom vibrational term every configuration of a defect gets the same vibrational free energy, so the relative populations inside the hop network, and with them the ratios, are those of the DFT enthalpies.
- **Fluxes** use D_depth = n·D·n along the depth direction n: in a laterally uniform wafer the gradient is along n, and the lateral flux components have no divergence.
- **Reactions** are 3D. A sink of radius r_c in an anisotropic medium becomes, after the scaling x_i → x_i/√D_i, an ellipsoid, so the diffusion-limited rate is k = 4π r_c D_cap with D_cap = √(D₁D₂D₃)/R_F(1/D₁, 1/D₂, 1/D₃) (R_F: Carlson elliptic integral; `core/diffusion_capture_coefficient.m`). A pair reacts with D_cap of the sum of the two tensors; equal principal values give back D_A + D_B. A quasi-1D diffuser explores the volume slowly: V_Ga at 1273 K has D_c = 2.2e-6 but D_cap = 1.6e-8 cm²/s, and O_i⁰ has D_b = 2.7e-4 but D_cap = 3.5e-6 cm²/s. The Coulomb factor uses the isotropic Coulomb energy at r_c (an approximation).
- **Not included.** The off-diagonal a*–c element (not reported for V_Ga and Ga_i). It is bounded by |D₁₃| ≤ √(D₁₁D₃₃); `examples/E19_diffusion_direction_Ga2O3.m` prints the resulting uncertainty of D_depth: a few % for V_Ga, up to ~40 % for Ga_i along (−201), and up to ~2× for O_i along (001) and (−201), whose a* and c values are nearly equal. Carrier mobilities and ε stay isotropic.
- `'Off'` (the default when the field is missing; the CdTe setups) makes every tensor isotropic: D = `cs_Do`·exp(−`cs_Emigration`/kT) everywhere, bit-identical to the isotropic program.

The Ga₂O₃ tensors (at 1273 K; ratios to the (001) value; `E19` prints the full table at 1273 and 1373 K):

| defect | tensor source | reference (database D) | [010] | (001) | (−201) |
|---|---|---|---|---|---|
| V_Ga (all configurations and charge states) | Lee et al., V_Ga³⁻; b axis fitted to Rock et al. (below) | c: Lee's D, 3.0e-3 cm²/s and 0.79 eV | 1.9e-7 (Lee: 3.6e-4) | 1 | 0.69 |
| Ga_i³⁺ | Lee et al. | c: Lee's D, 3.2e-3 cm²/s and 0.61 eV | 0.21 | 1 | 0.72 |
| O_i⁰ | McKnight, Lee, Ertekin; equal prefactors assumed | b: their D_Oi, 0.28 eV | 2.0e3 | 1 | 0.87 |
| O_i⁻, O_i²⁻ | same, O_i²⁻ values | b: their D_Oi, 0.24 eV | 5.3e3 | 1 | 1.0 |
| V_Ga–Sn_Ga pairs | isotropic: Frodason's (001) fit and Rock's [010] values agree within 0.5–1.5× | (001) normal, the SIMS fit | 1 | 1 | 1 |
| V_O | Kyrtsos et al. barriers, isotropic | E_m = 1.6, 2.1, 2.6 eV for q = +2, +1, 0 | 1 | 1 | 1 |
| other complexes, Sn_Ga | immobile | — | — | — | — |

**Experiments over computed ratios.** Where a measurement constrains a diffusivity, it is weighted above the computed tensors (`examples/E20_vacancy_diffusion_vs_experiments.m` repeats the comparison and the fit):

- **V_Ga–Sn_Ga pairs.** Frodason et al. fit D = 0.2·exp(−3.0 eV/kT) to SIMS on a (001) substrate; Rock et al. measured the vacancy diffusivity along [010] in Sn-doped (010) wafers (4e-13, 4e-13, 1.3e-12 cm²/s at 1000, 1050, 1100 °C, linear reaction-diffusion model, described as time-averaged lower bounds) and found it close to the pair D. The two directions agree within 0.5–1.5×, so the pair tensor is isotropic. (The NEB barriers with equal prefactors would have made [010] 7.6× faster.)
- **Free V_Ga along b.** In KROGER equilibrium at Rock's conditions (Sn 4e18 cm⁻³, 1 atm O₂) 25–39 % of the V_Ga are free. Lee's b/c ratio then makes the effective [010] vacancy diffusivity, Σ D·c/Σ c over the V_Ga-containing species (fast exchange between free and paired), 500–750× larger than Rock's values. The b-axis prefactor is a weighted fit instead: Rock's values with a factor-2 uncertainty, Lee's ratio (P_b = 2.84) as a prior with a factor-100 uncertainty, and Lee's b − c activation energy (0.99 eV) kept for the temperature dependence, which the three points do not fix. The fit gives P_b = 0.00146 (it was 0.023 with the earlier placeholder D₀ = 10⁻³ cm²/s and E_m = 1.0 eV along c): free V_Ga move along [010] about as fast as the pairs (3.9e-13 cm²/s at 1273 K), and the effective D is 0.75–1.85× Rock's. Along c and normal to (001) the free V_Ga stay ≥ 10⁶× faster, consistent with Rock's statement that Frodason's free V_Ga are at least 10³× faster than the vacancies they measured. The fit rests on the free fraction, which follows from the binding free energies of the Varley complexes; stronger binding would allow a faster b axis.
- **O_i** have no direct measurement. Their D along b is McKnight et al.'s isolated-interstitial diffusivity, D_Oi = 2.30e-4 (O_i⁰) and 6.33e-5 cm²/s (O_i²⁻) at 1200 K with 0.28 and 0.24 eV: a hop-network defect diffusivity without a defect concentration, so it can be used as an absolute value. McKnight et al.'s O_i self-diffusivities along [100] and [−201] bracket the activation energies of ¹⁸O tracer diffusion in UID crystals (Uhlendorf et al.: 3.2 ± 0.4 eV along [100], 5.0 eV along [−201]); the tracer D rises at low pO₂, where O vacancies take over (Uhlendorf and Schmidt 2024).
- **V_Ga and Ga_i along c** take Lee et al.'s absolute values (0.79 and 0.61 eV). The nudged-elastic-band barriers of Frodason et al. along [001] (0.97 eV for V_Ga³⁻ by the three-split path, 0.80 eV for Ga_i³⁺) are 0.2 eV higher; the dose-rate experiments of Azarov et al. give 0.8 ± 0.1 eV for the dominant intrinsic defect, attributed to V_Ga.
- **V_O** have no measurement of the vacancy itself. The database takes the PBE barriers of Kyrtsos et al.: the six lowest V_O²⁺ jumps percolate in every direction with at most 1.6 eV; the same jumps need up to 2.6 eV for V_O⁰; V_O⁺ takes the midpoint.

**Electronic carriers** (`conditions.carrier_*`, shared with KROGER through `core/carrier_list.m`). Any number of each kind, specified as parallel vectors in `conditions`:

| Field | Meaning |
|---|---|
| `carrier_names` | species names, also used in `rxns` |
| `carrier_kind` | 'band' (3D parabolic band, F₁/₂) or 'localized' (small polaron / self-trapped carrier, at most one per site) |
| `carrier_q` | −1 (electron-like) or +1 (hole-like) |
| `carrier_band_ref`, `carrier_dE` | level = E_c or E_v plus dE, in electron energy: +E_relax above E_v for an STH, −E_relax below E_c for an STE, +ΔE above E_c for a higher CB valley |
| `carrier_N_ratio` | band carriers: DOS = ratio·N_c or ratio·N_v (valley DOS, heavy/light-hole split) |
| `carrier_site_index`, `carrier_degen` | localized carriers: site density `num_sites(index)` and the degeneracy g of an occupied site |
| `carrier_mstar_th`, `carrier_mu300`, `carrier_mu_Texp` | band carriers (KROGER.D3RP1D only): thermal-velocity mass, mobility at 300 K, its T exponent; a localized carrier may have a mobility instead of a hopping D (Einstein relation) |
| `carrier_hop_D0`, `carrier_hop_Em` | localized carriers (KROGER.D3RP1D only): hopping diffusion (0 = immobile) |

Statistics for localized carriers: lattice gas, c = N_sites·g·e^η/(1 + g·e^η). The activity correction is δ = −ln(1 − c/N_sites) in closed form, so c can never exceed the site density. Every reaction that produces a carrier is reduced by exp(−δ): Pauli blocking for band carriers, site exclusion for localized ones. This keeps detailed balance exact for every carrier kind. The default network couples each listed carrier automatically (see Reactions).

The default database contains:

- the unrelaxed vacancies V_Ga1 and V_Ga2
- the three split vacancies of the Varley database: V_Ga1,ib and V_Ga1,ic (relax from V_Ga1) and V_Ga2,ia (relaxes from V_Ga2), all in charge states +1 … −3
- V_O1, V_O2, V_O3 in charge states +2, +1, 0
- Ga_i³⁺
- O_i in charge states 0, −1, −2 (Varley database)
- Sn_Ga in charge states +1 and 0
- six complexes from the Varley database: V_Ga2–Sn, V_Ga1,ib–Sn, V_Ga1,ic–Sn, Sn–V_O3, V_Ga1,ib–V_O1 and O_i–Sn

In total: 66 species and 269 reactions.

**Driving forces.** Every species moves down the gradient of its own electrochemical potential:

  η_i = g_i + kT[ln(c_i/N_i) + δ_i] + q_i ψ,  J_i = −(D_i c_i/kT) ∇η_i

δ_i is the Fermi–Dirac degeneracy correction, nonzero only for band carriers. In local equilibrium η_i = Σ_k dm_ik μ_k(x) − q_i E_F(x), so the same fluxes are diffusion down ∇μ_O, ∇μ_Ga and ∇E_F weighted by composition and charge. `D3RP_postprocess` reports the local μ_O(x,t) and μ_Ga(x,t) backed out from the V_O/O_i and V_Ga/Ga_i populations.

**Mediated diffusion** (`conditions.mediated_diffusion_flag = 'On'`; default 'Off'). This is the KROGER SQ approach for defects that move by exchange with another defect (e.g. Sn_Ga with V_Ga). A chargestate whose `cs_diffusion_mediator_name` is set (a chargestate name, or a defect name for all its chargestates) diffuses with

  D_eff(x,t) = cs_Do·exp(−cs_Emigration/kT) · a_med(x,t)

- With `mediated_diffusion_norm = 'site_fraction'`, a_med = Σ c_m/N_m, the mediator site fraction; cs_Do is then the D at unit mediator site fraction.
- With `'concentration'`, a_med = Σ c_m, the literal SQ-draft form; cs_Do then has units of cm⁵/s.

The face value is the average of the two nodes. Diffusion-limited reactions of a mediated species use D_eff, so their kf and kb scale with the local mediator. Mediation changes mobility only, never thermodynamics: with it on, the kinetics change but the equilibrium state is the same. KROGER SQ files that give the mediator as `cs_diffusion_mediator_index` are converted to names on load.

Mediated diffusion neglects the flux of the mediator that the exchange carries. When that matters, model the mobile pair explicitly instead: make the complex (e.g. V_Ga2–Sn) mobile in the defect database. It then forms and dissociates by reaction and diffuses with its own D. The Ga₂O₃ database does this for Sn: isolated Sn_Ga is immobile and the V_Ga–Sn_Ga pairs diffuse, the mechanism of Frodason et al. (APL Mater. 11, 041121 (2023)) and Rock et al. (APL Mater. 12, 081101 (2024)). Treating the pair as the mobile species includes the correlation of the Sn and vacancy jumps.

**Poisson.** −∇·(ε∇ψ) = e Σ q_i c_i, solved simultaneously with all species (no Gummel splitting).

**Carrier statistics.** `Boltz_or_FD_flag`:

- 'Boltz': Boltzmann everywhere.
- 'FD': full Fermi–Dirac F₁/₂ everywhere (the setting KROGER's Ga₂O₃ scripts use).
- 'Hybrid': Boltzmann unless a quasi-Fermi level is within `FD_threshold_kT` (3 kT) of its band edge, full FD inside that, and a C¹ smoothstep blend over `FD_blend_kT` (1 kT) between.

Transport uses the generalized Scharfetter–Gummel flux with the degeneracy correction. Reactions are Pauli-blocked: every direction is multiplied by exp(−δ) for each band carrier it produces, so detailed balance stays exact for degenerate carriers. The same δ(x) is used in transport, reactions, boundary values and the equilibrium solvers, so every option is internally consistent (exact equilibrium with respect to its own statistics).

**Assessment of the hybrid statistics.** Boltzmann overestimates n relative to FD by 0.09 % at η = (E_F − E_c)/kT = −6, 0.24 % at −5, 0.65 % at −4, 1.7 % at −3, 4.7 % at −2, 12 % at −1 and 31 % at 0. The hybrid therefore differs from full FD by at most 0.65 %, at η = −4, the Boltzmann side of the blend. That corresponds to an E_F error of ≤ 0.0065 kT (0.7 meV at 1000 °C).

The hybrid's speed advantage was measured on the 650 µm, 1000 °C, 1 h case:

- **Cost per evaluation.** Below r = n/Nc = e⁻² the exact inverse of F₁/₂ is evaluated by its power series in r (seven exact coefficients, machine precision; the first four are the Joyce–Dixon coefficients). Newton is used only closer to the band. With that, full FD costs the same per residual/Jacobian evaluation as the hybrid (3.1 ms / 28 ms for 173 nodes).
- **Whole run.** Full FD took 263 s, 463 steps and 1900 LU factorizations; the hybrid took 195–202 s, 460 steps and 1463. The difference comes from Newton convergence along the step sequence (40 vs 26 Newton failures), not from evaluating the statistics; the cause has not been isolated.
- **Results.** Bulk E_F agrees to 0.01 meV, surface growth is 1.3848 vs 1.3874 nm, and all concentrations agree within 1.4×10⁻³. For comparison, two FD runs whose statistics agree to 10⁻¹⁵ differ by 9×10⁻⁴, so the hybrid-vs-FD difference is at the level set by the time-integration tolerance (rtol = 0.02, the default then).

Conclusion: for these anneals the hybrid is about 30 % faster, and its error is below the integration tolerance and below 0.7 meV in E_F by construction. It remains the default. Use 'FD' for strongly degenerate cases or when KROGER.D3RP1D must match KROGER's 0D 'FD' results exactly.

**Fermi–Dirac functions: shared with KROGER.** KROGER.D3RP1D now uses KROGER's own `core/n_Fermi_Dirac.m` and `core/eta_Fermi_Dirac.m`, vectorized with their call signatures unchanged:

- `n_Fermi_Dirac` keeps the Mohankumar–Natarajan algorithm for −2 ≤ η ≤ 40, uses the exact alternating series below −2 and the Sommerfeld expansion above 40, and returns dn/dη = N·F₋₁/₂ as a second output.
- The Sommerfeld branch matters: the cost of the pole correction grows like √η. Newton iterates in the transport solver can briefly reach η ~ 10⁴, which had made a short anneal 3× slower.
- `eta_Fermi_Dirac` uses the exact inverse series for n/N < e⁻² and Newton otherwise.
- Against the previous scalar versions they agree to 4e-13 (F₁/₂) and 2e-12 (inverse), and are 80× and 30× faster on vectors.

The carrier statistics (`carrier_degeneracy`, `carrier_lnr_from_eta`) are also core functions, so KROGER's equilibrium and full-quench solvers and KROGER.D3RP1D use the same code.

### Reactions

The network is exactly the open, non-frozen reactions of the `rxns` database. Mass action applies: rate = kf·Π c_reac^ν − kb·Π c_prod^ν.

The forward rate constant is set by `rate_type`:

| `rate_type` | kf | use |
|---|---|---|
| `'diffusion'` | 4π r_c (D_A + D_B)·f_C·exp(−E_a/kT) | encounter-limited reactions of two mobile species; e⁻ or h⁺ may be one of them (D from the mobility) |
| `'SRH'` | σ v_th·exp(−E_a/kT), v_th = (3kT/m*_th)^½ of the e⁻ or h⁺ reactant | band-carrier capture parameterized by a cross section |
| `'arrhenius'` | k₀·exp(−E_a/kT) | unimolecular steps (relaxation, self-trapping), band-to-band (k₀ = B), Auger (k₀ = C_n, C_p), or any fitted rate |

Auger recombination is off unless the generation fields `auger_Cn_cm6_s` and `auger_Cp_cm6_s` of `rxns_generate` are set (cm⁶/s, default 0). Each adds one reaction per pair of bands, e + e + h → e at C_n and e + h + h → h at C_p (category `'auger'`). The back reactions, impact ionization, follow from detailed balance, so the net rate is (C_n n + C_p p)(np − n_i²). The hypothetical AB problem takes them as the parameters `auger_Cn_cm6_s` and `auger_Cp_cm6_s`.

f_C = δ/(e^δ − 1), with δ = q_A q_B e²/(4πε kT r_c). This is the Debye–Smoluchowski factor, switched by `coulomb_flag`.

The reverse rate is set by `kb_mode`:

- `'DetailedBalance'` (default): kb = kf·ΠN_reac/ΠN_prod·exp[(Σg_prod − Σg_reac)/kT], using the defect-database energies.
- `'Eb_attempt'`: kb = kb_k0·exp(−E_b/kT), with E_b = Σg_reac − Σg_prod. This uses the binding energy literally as the dissociation barrier, but it is not detailed balanced.
- `'delta_G'`: detailed balance with a user-specified standard reaction free energy `rxns.delta_G` (the SQ-draft convention, K_eq = exp(−ΔG/kT) in activities c/N).

With detailed balance, the binding energy of a complex appears as the extra activation for dissociation, on top of the migration barrier inside kf.

The standard network (`rxns_generate`) contains:

1. **SRH capture/emission** between adjacent chargestates, `rate_type 'SRH'`, for every band carrier: X^q + e_k ⇌ X^(q−1) and X^(q−1) + h_k ⇌ X^q, each with the v_th of that band. Emission follows from detailed balance, e.g. e_n = σ_n v_th N_c exp[−(E_c − ε(q/q−1))/kT] × degeneracy ratio.
2. **Band-to-band** e + h ⇌ 0.
3. **Interband / intervalley transfer** between band carriers of the same sign (if more than one band is listed), fast arrhenius.
4. **Self-trapping** of every localized carrier from every band carrier of the same sign, e.g. h ⇌ STH_k with kf = ν₀exp(−0.1 eV/kT). With g_STH = −(E_v + 0.4 eV), detailed balance gives the 0.5 eV detrapping activation.
5. **Polaron recombination** of every localized carrier with every band carrier of opposite sign (STH + e ⇌ 0, STE + h ⇌ 0), `'SRH'` with the polaron's cross section.
6. **Relaxation** of unrelaxed V_Ga into its split configurations.
7. **Complex formation** A^qa + B^qb ⇌ AB^(qa+qb) for all charge combinations with at least one mobile partner, diffusion limited.
8. **Frenkel pairs** V^q + I^q′ ⇌ (q+q′) h⁺ (or e⁻; the first band hole/electron of the list), for V_Ga/Ga_i and V_O/O_i.
9. **Frenkel pairs inside complexes** (`complex_frenkel`) X^qx + AB^qc ⇌ A^qa + carriers: an interstitial (or vacancy) X fills the vacancy (or interstitial) B of a complex AB = A + B, the reverse of a Frenkel pair forming next to A. In Ga₂O₃: O_i + (V_Ga1,ib–V_O1) ⇌ V_Ga1,ib, O_i + (Sn_Ga–V_O3) ⇌ Sn_Ga, V_O + (O_i–Sn_Ga) ⇌ Sn_Ga, Ga_i + (V_Ga–Sn_Ga) ⇌ Sn_Ga and Ga_i + (V_Ga1,ib–V_O1) ⇌ V_O1 (64 reactions, ΔG between −2.5 and −9.8 eV). qa is the chargestate of A closest to qx + qc and band carriers take the rest, so each pair of reactant chargestates has one reaction and is captured once. Without these, a vacancy held in an immobile complex can leave only by dissociation, against its binding energy (~4 eV for V_Ga1,ib–V_O1).

### Carrier capture: cross section or diffusion limited?

Capture of a band carrier by a defect and the reaction of two defects are both encounter problems: the carrier must reach the defect, and the encounter must then end in capture. The two parameterizations describe the same rate in different limits.

**Diffusion limit.** The carrier's diffusivity follows from its mobility by the Einstein relation, D = μkT/q, and μ = qτ_m/m*. With the rms thermal speed v_th = (3kT/m*)^½, D = v_th²τ_m/3 = λv_th/3, where λ = v_thτ_m is the momentum mean free path. The Smoluchowski encounter rate on a capture sphere of radius R is

  k_D = 4πR D = (4π/3) R λ v_th

so in this limit the equivalent capture cross section is σ_D = k_D/v_th = (4π/3)Rλ. For a Coulomb-attractive center, R is set by the Coulomb field: with the Debye–Smoluchowski factor, k → 4π r_o D for r_o ≫ r_c, where r_o = |q_A q_B| e²/(4πε kT) is the Onsager radius. For a singly charged center this is the Langevin rate eμ/ε.

**Ballistic limit.** If λ ≫ R, the carrier crosses the capture region without scattering. The encounter rate is then limited by kinetic theory, k ≈ πR² v_th, and does not depend on the mobility. This is the regime the SRH form σv_th represents directly.

**Sticking probability.** An encounter must also dissipate the binding energy, by multiphonon emission or a cascade through excited states. The measured σ contains this probability, including any multiphonon barrier E_a (σ = σ_∞ exp(−E_a/kT)). That part is not a transport property.

**Combined.** A standard interpolation (Collins–Kimball; Lax for cascade capture) treats encounter and capture as resistances in series:

  1/k = 1/k_D + 1/(σ v_th)

The cross section is therefore not free: the effective σv_th can never exceed the diffusion-limited encounter rate k_D (with the Coulomb factor).

**Numbers for β-Ga₂O₃ with the present parameters** (m*_th,e = 0.28, μ_n(300 K) = 150 cm²/Vs, m*_th,h = 3, μ_p(300 K) = 5 cm²/Vs, μ ∝ T^−1.5, ε_r = 10):

| | T | μ (cm²/Vs) | D (cm²/s) | v_th (cm/s) | λ (nm) | r_o (nm) | 4π r_o D (cm³/s) | equivalent σ (cm²) |
|---|---|---|---|---|---|---|---|---|
| e⁻ | 300 K | 150 | 3.9 | 2.2×10⁷ | 5.3 | 5.6 | 2.7×10⁻⁵ | 1.2×10⁻¹² |
| e⁻ | 1273 K | 17 | 1.9 | 4.5×10⁷ | 1.2 | 1.3 | 3.1×10⁻⁶ | 6.8×10⁻¹⁴ |
| h⁺ | 1273 K | 0.57 | 0.063 | 1.4×10⁷ | 0.14 | 1.3 | 1.0×10⁻⁷ | 7.5×10⁻¹⁵ |

- **Electrons:** λ ≈ r_o at both temperatures (λ and r_o both scale as 1/T here). Electron capture by charged centers is therefore between the ballistic and diffusive limits, and neither form alone is exact.
- **Neutral centers** (R ≈ 5 Å): k_D = 1.2×10⁻⁶ cm³/s for electrons at 1273 K. The default σ_n = 10⁻¹⁵ cm² gives σv_th = 4.5×10⁻⁸, well inside the bound.
- **Holes:** λ is shorter than a bond length, so hole capture is diffusion limited (and holes self-trap). The default attractive σ_p = 10⁻¹⁴ cm² gives σv_th = 1.4×10⁻⁷ cm³/s, above the hole diffusion limit of 1.0×10⁻⁷ cm³/s. The default hole cross sections should be capped at the diffusion limit, or the hole capture reactions written as `'diffusion'` reactions.

**In the code.** Both parameterizations are available per reaction in `rxns`:

- `'SRH'` with σ (and optionally E_a) for measured or computed cross sections.
- `'diffusion'` with e⁻ or h⁺ as a reactant and a capture radius. kf = 4π r_c (D_carrier + D_defect)·f_C uses the carrier D from the mobility (Einstein relation), and E_a can carry a multiphonon barrier.

The Einstein relation used for D is the nondegenerate one. For degenerate carriers the generalized relation D = (μkT/q)F₁/₂/F₋₁/₂ applies, which increases D near the band edge; the transport flux already includes this through δ.

### Surfaces, wafer, initial state

**Surfaces.** Each face is held at T_anneal in equilibrium with its ambient. The element chemical potentials come from the function named in `conditions.ambient_mu_function`, called as `mu = f(T, ambient, conditions, defects)` with `ambient = conditions.ambient_left` or `ambient_right`; μ is 1 × num_elements, NaN for elements the ambient does not set. `D3RP_constant_ambient_mu` takes the μ vector itself as the ambient value; `D3RP_Ga2O3_ambient_mu` takes pO₂:

- μ_O = G_O2(T, pO₂)/2 and μ_Ga = (G_Ga2O3 − 3μ_O)/2, capped at G_Ga_ls (Ga-precipitation limit).
- The surface Fermi level is pinned: `EFs_ref` = 'Ec' (E_c − E_F given), 'Ev', or 'bulk'. Or it is free, `EFs_ref` = 'equilibrium' (symmetric half wafer only): no surface states, so it is solved at every time step (as φ at the first node) from equilibrium of the surface with the ambient for the exchanging species and the mobile carriers, together with zero field at the surface (no surface charge: the Poisson row of the first node keeps its natural outer face). Poisson then holds the wafer neutral, so with the charge-conserving species balances no net charge crosses the surface: every charged defect that enters brings its electrons or holes. The initial state is then uniform up to the surface (flat bands at the bulk Fermi level), and `result.EFs_left_t` gives the surface Fermi level at every output time (`D3RP_surface_concentrations`). The wafer's total charge is then held exactly: the charge that a node of new crystal brings when the surface grows, and the charge change of the dopant rescaling, are taken back from the free carriers (a uniform relative change of the more abundant band carrier), and a receding surface merges every species into the next node.
- Mobile species whose elements all have a finite surface μ are held at surface equilibrium ('Dirichlet') or exchange with velocity v ('Robin').
- Species of elements the ambient does not set (Sn in Ga₂O₃), STH and immobile species have no-flux conditions, so Sn never leaves.
- `conditions.mu_surface_extra` (optional; NaN = keep) overrides individual entries.
- The T-dependent chemical potentials need KROGER's G thermochemistry functions G_O2_gv / G_Ga2O3_ls / G_Ga_ls (or G_*) on the path. They are not distributed with the repository; without them, use `T_dep_matrix_mu_flag = 'Off'` with `mu_O_fixed` and `mu_Ga2O3`.

**Floating wafer, no bias, no current.** The electron electrochemical potential is the same at both faces initially. With identical faces the half wafer is simulated with a mirror plane, and zero total current is exact by symmetry. With different faces, the potential difference V_R between the faces is an extra unknown, fixed by zero total (conduction + ionic + displacement) current. The wafer (semiconductor space charge plus surface-state charge) is neutral by Gauss's law; `Q_total` in the output checks this.

**Growth element and surface growth.** `conditions.growth_element` names an element whose atoms, on leaving the crystal, form new crystal with the ambient (Ga in Ga₂O₃); `growth_element_sites` lists the sublattices in `num_sites` that hold it, so its density is n = Σ num_sites(growth_element_sites). Without a growth element the surfaces stay fixed. For Ga₂O₃: Ga that leaves the crystal through a surface (for example by injecting V_Ga) reacts with O₂ to form new Ga₂O₃. The net Ga flux into each surface comes from the discrete balance at the surface node and is integrated with the same BDF formula as the species, so the bookkeeping is exact. The surface advances by ΔN_Ga/n_Ga (n_Ga = 3.82×10²² cm⁻³); for example, 10¹⁸ cm⁻³ V_Ga over 100 µm gives 2.6 nm of new Ga₂O₃. With `surface_growth_flag = 'On'` the mesh grows by fresh surface nodes of size `mesh_h0_nm`. These nodes are Sn-free and in equilibrium with the ambient, so the boundary condition follows the moving surface. A receding surface removes nodes and keeps their Sn. `growth_balance_error` checks it.

**Initial state.** `init_mode`:

- 'fullquench': KROGER equilibrium at T_init with the ambient `ambient_init` (e.g. growth), then family totals frozen and chargestates re-equilibrated at T_anneal.
- 'equilibrium': full equilibrium at T_anneal and `ambient_init`.
- `conditions.init_mu` (1 × num_elements, optional) gives the initial chemical potentials directly instead.
- 'user': supply profiles.

At t = 0 the chargestates, carriers and STH are put in electronic quasi-equilibrium with the surface band bending (nonlinear Poisson solve).

## Quasi-Fermi-level engine (0D steady state under illumination or injection)

`D3RP_Ga2O3_QFL_Master_Script.m` → `D3RP_qfl_steady_state(conditions, defects, rxns)`.

**Inputs.**

- Temperature `qfl_T`.
- Pairs of quasi-Fermi levels: `qfl_EFn_below_Ec` and `qfl_EFp_above_Ev`, or absolute values `qfl_EFn` and `qfl_EFp`.
- Defect family totals, `qfl_totals_mode`:
  - 'fullquench': KROGER equilibrium at T_init and pO₂_init, frozen;
  - 'equilibrium': equilibrium at qfl_T;
  - 'user': supplied totals.

**What is solved.**

- **Band carriers are fixed.** Every electron-like band carrier of the carrier list follows EF_n, and every hole-like one EF_p (Fermi–Dirac or hybrid statistics).
- **Unknowns.** The chargestates of every defect and every localized (self-trapped) carrier.
- **Equations.** Steady state of the electronic reactions of the `rxns` database:
  - capture and emission between chargestates of one defect, for every band carrier;
  - self-trapping and detrapping;
  - polaron recombination.

  Defect totals are held fixed. Rates are the same mass-action, detailed-balance and Pauli/site-exclusion expressions as in the transport model, so any reaction added to `rxns` (cross sections, barriers, extra capture paths) is used automatically.
- **Frozen reactions.** Reactions that change the identity of a defect (complex formation, Frenkel, relaxation) are not used.
- **Band-only reactions.** Band-to-band and interband reactions only give the radiative rate U_rad.

**Method.** Newton iteration on w = ln c, with each balance written as ln(inflow) − ln(outflow) and each family constraint as ln(Σc) − ln(C_tot). These are nearly linear in w, so 4–8 iterations converge to 1e-13 even with chargestates spanning hundreds of decades.

**Outputs** (`D3RP_qfl`, results only):

- concentrations `C` (cases × species; order from `kinetic_species`);
- `U_SRH`, the recombination through defects and polarons, counted with the minority-flux carrier and reported with its roundoff bound;
- `U_rad`;
- the net rate of every electronic reaction (`rate`, with `rate_rxns_index` pointing into `rxns`);
- the net charge `Q`.

Charge neutrality is not imposed, because the quasi-Fermi levels are inputs.

**Validation.**

- With EF_n = EF_p the engine reproduces the dark full-quench distribution to 3e-14 (detailed balance), and U_SRH ≈ 1e-64 cm⁻³ s⁻¹.
- Family totals are kept to 1e-14.
- A 39-case sweep at 300 K takes under 1 s.

**Possible extensions.**

- Solve for the quasi-Fermi-level splitting from a generation rate G (U_SRH + U_rad = G) with charge neutrality.
- Add optical capture/emission rates as extra reactions.

## Precipitates (clusters) in the 1D model

`KROGER.D3RP1D(conditions, defects, rxns, precips)` takes an optional struct array of precipitate definitions (`core/precips_new.m`). The size distribution of each type is appended at every node as immobile, neutral pseudo-species (`core/precips_attach.m`). These pseudo-species are solved fully coupled with transport, reactions and Poisson. Nucleation, growth and dissolution (`core/precips_rates.m`) use the local monomer and carrier concentrations.

Near a surface, monomers escape to the surface, so the precipitates there dissolve and a denuded zone forms. Deeper in the wafer they absorb the supersaturated monomers. Two optional inputs:

- `conditions.precips_init_cells` (nz × 1) gives uniform initial cell populations, e.g. seeds for heterogeneous nucleation;
- `conditions.precips_k2_other` adds the sink strength of other sinks (dislocations, cm⁻²) to the Brailsford–Bullough factor.

The profiles gain the fields `precips_number`, `precips_units` and `precips_mean_radius_nm`. The model is described in `../KROGER.DK/README_DK_SQ.md`. `D3RP_CdTe_Te_precipitates_example.m` runs Te precipitates in CdTe.

**Other materials.** Give `ambient_mu_function` (e.g. `D3RP_constant_ambient_mu` with the μ vectors as `ambient_left`, `ambient_right`, `ambient_init`), leave out `growth_element` unless the surface grows, and run `D3RP_Set_Solver_Defaults`. `D3RP_CdTe_Te_precipitates_example.m` shows this.

## Reaction database (`rxns`)

`rxns` is the master list of the network. It is built by `D3RP_Ga2O3_Build_Reactions.m`; the file can also be edited directly (load, change, save). One row per reaction:

| Field | Size | Meaning |
|---|---|---|
| `num_rxns`, `format_version` | scalar | |
| `rxn_names`, `rxn_category`, `notes` | N×1 cell | label; 'SRH_e', 'SRH_h', 'band_to_band', 'auger', 'interband', 'self_trapping', 'polaron_recombination', 'relaxation', 'complex', 'frenkel', 'complex_frenkel', 'user' |
| `reactant_names`, `reactants`, `r_stoich` | N×k_r | species names (authoritative), their indices, stoichiometric coefficients |
| `product_names`, `products`, `p_stoich` | N×k_p | same for products; k_p ≥ 1 so the SQ-draft N×1 layout still fits |
| `rate_type` | N×1 cell | 'diffusion', 'SRH' or 'arrhenius' |
| `k0`, `sigma`, `capture_radius`, `coulomb_flag`, `E_activation` | N×1 | rate-law parameters (NaN where unused) |
| `kb_mode`, `kb_k0`, `delta_G` | N×1 | reverse-rate model |
| `open_rxns`, `frozen_rxns` | N×1 logical | closed = not in the network; frozen = kept in the file with zero rate |
| `defects_file`, `creation_date` | char | defect database the indices refer to |

**Species identification.** Species are identified by name. The index arrays hold the chargestate index in the defect database named in `defects_file` (KROGER compatible). Electronic carrier k of `conditions.carrier_names` has code −k, and 0 marks an empty slot. On load:

- If a file has names and indices that disagree, the names win (with a warning) and the indices are re-resolved against the current database.
- A file with indices only (the SQ-draft `example_rxns.mat`) gets its names from the indices.
- Missing fields get defaults: 'diffusion', 'DetailedBalance', open, not frozen.

A reaction whose species are not simulated is left out with a warning; `kinetic_defect_list` selects a subset of defects. Unbalanced reactions (charge or atoms) are an error.

## Numerical method (replacing the PVRD/ASU engine)

- **Unknowns.** ψ/kT and w = ln(c + c₀) per species and node, node-major ordering (banded sparse Jacobian). The shifted log keeps c ≥ 0 and spans 40 decades. It stays well conditioned for negligible species, where plain ln c makes a species' balance degenerate into a spurious constraint on ψ. The default c₀ (`conditions.solver.c_shift`) is 1e3 cm⁻³, far below `atol_conc`. Species below c₀ behave almost linearly in w, so Newton converges for trace species; with c₀ = 1 cm⁻³ it can cycle on species at 1–1000 cm⁻³ (O_i at the centre of a Ga₂O₃ wafer after ~1e3 s, E11).
- **Coupling.** Fully coupled Newton on all equations including Poisson, using the analytic Jacobian (verified against finite differences, including mediated diffusion) and chord iterations that reuse the LU factorization while they contract. The Jacobian is badly conditioned (fast reactions next to slow transport), so its rows are equilibrated (largest entry 1) before the banded LU; without that, the potential updates are inaccurate and Newton diverges for steps of ~1 ms and longer. A chord step that would have to be clipped is not applied: the Jacobian is refreshed and the step recomputed, because a factorization from a slightly different state can be wrong by orders of magnitude in nearly singular directions. A chord iteration that still does not converge (it can cycle between two updates of a trace species near its noise floor) is retried once from the predictor with full Newton, a fresh Jacobian at every iteration, before the time step is cut (`full_newton_retries` in the solution).
- **Time stepping.** Variable-step BDF2 with a predictor–corrector local error estimate on ln c (weighted by c/(c+atol)) and ψ/kT. BDF1 is used when BDF2 would demand negative concentrations (positivity check), after mesh changes, and after repeated failures. Outputs land exactly on `t_out`. The local error tolerance is `conditions.solver.rtol`, default 1e-3 (0.02 before December 2026): over a decay followed for many time constants the global error grows to about 2 % at 1e-3 and 10 % at 0.02, and 2e-4 brings it under 1 %.
- **Flux discretization.** Scharfetter–Gummel with a robust Bernoulli function; finite volumes give exact discrete conservation of every element.
- **Mesh.** Geometric refinement at the surfaces (0.5 nm first spacing, which resolves the Debye length and depletion region) up to 5 µm in the interior; about 170 nodes for the 650 µm half-wafer.

Issues fixed relative to the PVRD engine:

- non-conservative e/h contact rows
- penalty-type "Dirichlet" conditions
- decoupled Gummel Poisson iteration
- no positivity safeguard
- first-order time stepping without error control
- Kf and Kb entered independently, so detailed balance was not guaranteed

## Defect database fields added to the KROGER format

Per chargestate:

- `cs_formation_vibrational_entropy` (num_cs × 1 cell): [] or a table [T (K), ΔS_vib (k_B)] per chargestate, T increasing; missing = none (the per-atom estimate). `defects_db_insert_intermediates` copies the table of the chargestate an intermediate is made from
- `cs_Do` (cm²/s) and `cs_Emigration` (eV): D along `cs_D_reference_direction`
- `cs_D_reference_direction` (`'[uvw]'` or `'(hkl)'`), `cs_D_axes_prefactor` and `cs_D_axes_Eact` (num_cs × 3, along a*, b, c): the shape of the diffusion tensor; missing = isotropic
- `cs_diffusion_mediator_name`
- `cs_is_placeholder`
- `cs_source_names`

Per defect:

- `defect_is_complex`
- `defect_constituents` {A, B}
- `defect_relax_parent`
- `defect_source_names` and `defect_notes`

## Sources of the Ga₂O₃ diffusion and reaction parameters

Checked against the papers in December 2026 (database `Ga2O3_D3RP_*_12082026.mat`; the builders carry the same notes).

| Quantity | Value in the database | Source |
|---|---|---|
| V_Ga (all configurations, charge states) along c | D₀ = 3.0e-3 cm²/s, E_m = 0.79 eV (isolated-defect D of V_Ga³⁻: 6.61e-10 at 600 K, 1.45e-6 cm²/s at 1200 K) | Lee, Scarpulla, Ertekin, [Phys. Rev. Mater. 8, 054603 (2024)](https://doi.org/10.1103/physrevmaterials.8.054603) |
| V_Ga tensor shape (a*, c) | ratios of Lee's D at 600 K; E_a* − E_c = 0.97 eV, E_b − E_c = 0.99 eV | same |
| V_Ga along b | P_b = 0.00146 relative to c, weighted fit to the vacancy D measured normal to Sn-doped (010) wafers (4e-13, 4e-13, 1.3e-12 cm²/s at 1000, 1050, 1100 °C in O₂) | Rock et al., [APL Mater. 12, 081101 (2024)](https://doi.org/10.1063/5.0206398) |
| V_Ga NEB barriers (comparison) | 0.97 eV [001] (three-split path), 2.08 eV [100], [010] | Frodason, Varley, Johansen, Vines, Van de Walle, [Phys. Rev. B 107, 024109 (2023)](https://doi.org/10.1103/PhysRevB.107.024109) |
| V_Ga migration, experiment (comparison) | 0.8 ± 0.1 eV (dose-rate effect, 25–250 °C, Ga sublattice); Lee et al. also compare 0.60–0.65 eV (Fleischer et al.) and 0.86 eV (Ghadbeigi et al.), and not 1.2 eV (Ingebrigtsen et al.) | Azarov, Venkatachalapathy, Monakhov, Kuznetsov, [Appl. Phys. Lett. 118, 232101 (2021)](https://doi.org/10.1063/5.0051047) |
| Ga_i³⁺ along c | D₀ = 3.2e-3 cm²/s, E_m = 0.61 eV (2.43e-8 at 600 K, 8.89e-6 cm²/s at 1200 K); shape from the same tensor | Lee et al. (2024); NEB 0.72, 0.80, 1.02 eV along [010], [001], [100] in Frodason et al. (2023) |
| V_O | D₀ = 1e-3 cm²/s (a²ν₀/6), E_m = 1.6, 2.1, 2.6 eV for q = +2, +1, 0, isotropic | PBE barriers of Kyrtsos, Matsubara, Bellotti, [Phys. Rev. B 95, 245202 (2017)](https://doi.org/10.1103/PhysRevB.95.245202): the six lowest V_O²⁺ jumps (1.2–1.6 eV) percolate; V_O⁰ up to 2.6 eV on them; V_O⁺ interpolated |
| O_i⁰, O_i⁻, O_i²⁻ along b | D₀ = 3.45e-3, 6.45e-4, 6.45e-4 cm²/s; E_m = 0.28, 0.24, 0.24 eV; a*, c barriers 1.17, 1.11 eV (O_i⁰) and 1.18 eV (O_i²⁻); equal prefactors assumed | McKnight, Lee, Ertekin, [Phys. Rev. B 112, 024112 (2025)](https://doi.org/10.1103/tx7k-l4bq) |
| O self-diffusion, experiment (comparison) | ¹⁸O tracer: 3.2 ± 0.4 eV along [100]; 5.0 eV along [−201] (1100–1600 °C); D rises at low pO₂ (1375 °C) | Uhlendorf, Galazka, Schmidt, [Appl. Phys. Lett. 119, 242106 (2021)](https://doi.org/10.1063/5.0071729); Uhlendorf, Schmidt, [Phys. Rev. Mater. 7, 093402 (2023)](https://doi.org/10.1103/physrevmaterials.7.093402) and [Z. Naturforsch. B 79, 225 (2024)](https://doi.org/10.1515/znb-2023-0091) |
| V_Ga–Sn_Ga pairs | D = 0.2·exp(−3.0 eV/kT) cm²/s (3.0 ± 0.4 eV, SIMS on (001) substrates with 1.4e18 Sn, 1050–1250 °C in O₂), isotropic; NEB 3.42, 3.15, 3.37 eV along [100], [010], [001]; their fit took free V_Ga as slow (0.1 cm²/s, 2.1 eV) and the pair binding as 1.6 eV | Frodason, Krzyzaniak, Vines, Varley, Van de Walle, Johansen, [APL Mater. 11, 041121 (2023)](https://doi.org/10.1063/5.0142671); consistent with Rock et al. (2024) |
| V_Ga relaxation (unrelaxed → split) | 0.43 eV (V_Ga1 → ib), 0.34 eV (V_Ga1 → ic), 0.66 eV (V_Ga2 → ia), every charge state | NEB for V_Ga³⁻, Frodason et al. (2023), Table I; the arXiv version of Lee et al. (arXiv:2402.09354, Table S2) gives 0.48, 0.31 and (from V_Ga1) 0.40 eV |
| attempt frequency ν₀ | 10¹³ s⁻¹ | used by Kyrtsos et al., Frodason et al. (2023, PRB) and Lee et al. ("a typical phonon frequency"); Frodason et al. (2023, APL Mater.) use 10¹⁴ s⁻¹ (θ_D = 738 K) for V_Ga–Sn_Ga dissociation, which this database takes from detailed balance |
| capture radius r_c | 5 Å; with the Debye–Smoluchowski factor (ε_r = 10) V_Ga³⁻ + Sn_Ga⁺ capture gets 33–38 Å at 1050–1250 °C | 5 Å is the radius of the trap-limited ²H diffusion model of β-Ga₂O₃ in Knausgård Hommedal et al., [J. Appl. Phys. 135, 170902 (2024)](https://doi.org/10.1063/5.0205866); Frodason et al. (2023, APL Mater.) fitted 28–32 Å for V_Ga³⁻ + Sn_Ga⁺ |

## Placeholders to replace

| Item | Current value | Where |
|---|---|---|
| Sn_Ga⁰ | E_c(0 K) − 0.05 eV = 5.05 eV on the absolute scale, g = 2 (the builder takes Eg0 from the material conditions). Fixed on that scale, the level lies above E_c(T) at anneal temperatures (f = 0.40), so Sn stays ionized; a table ΔS_vib = f·ΔEg(T)/(k_B T) would make it follow the CB | defect DB builder |
| V_O diffusion | D₀ = 10⁻³ cm²/s (a²ν₀/6) and computed (PBE) barriers only (see Sources); V_O⁺ interpolated | defect DB builder |
| O_i a*/c prefactors relative to b | 1 (only plotted by McKnight et al.) | defect DB builder |
| O_i⁻ diffusion | the O_i²⁻ values | defect DB builder |
| Sn_Ga | immobile: Sn moves only within V_Ga–Sn_Ga pairs | defect DB builder |
| V_Ga–Sn_Ga pairs | D = 0.2·exp(−3.0 eV/kT) cm²/s, isotropic, for every configuration and charge state (Frodason et al. APL Mater. 11, 041121 (2023): fit to SIMS on a (001) substrate at 1050–1250 °C, 3.0 ± 0.4 eV). At 1000–1100 °C it is within 0.5–1.5× of the vacancy diffusivity Rock et al. (APL Mater. 12, 081101 (2024)) measured along [010] in Sn-doped material | defect DB builder |
| free V_Ga along b | P_b = 0.00146 relative to c: fit to Rock's [010] values (see above) | defect DB builder |
| other complexes | immobile | defect DB builder |
| σ (SRH) | attractive 10⁻¹⁴, neutral 10⁻¹⁵, repulsive 10⁻¹⁷·100^−(\|q\|−1) cm². The attractive hole value exceeds the hole diffusion limit at 1000 °C (see above) | `rxns_default_sigma`, reaction DB builder |
| V_Ga relaxation barrier | 0.5 eV only for a split configuration without a computed barrier (none in the current database) | reaction DB builder |
| r_c | 5 Å, the value of earlier Ga₂O₃ reaction-diffusion models; not measured | reaction DB builder |
| B_rad | 10⁻¹¹ cm³/s | reaction DB builder |
| m*_th,h, μ_p | 3 m₀, 5 cm²/Vs | material conditions |

## Outputs (`D3RP_sol`)

- `prof(k)`: per output time, with `x_um`, `depth_um`, `C` (J × Ns), `psi`, `EC`, `EV`, `EFn`, `EFp` (first band electron and hole), `EF_carriers` (J × K, every carrier), `Cfam` (defect-family totals) and `mu` (J × num_elements local chemical potentials, NaN for elements without native defects).
- `areal_fam`: depth-integrated totals.
- Charge: `Q_bulk`, `sigma_L/R`, `Q_total` and `vR`.
- Conservation: `element_totals` (num_elements × nt), `growth_L_nm`, `growth_R_nm`, `growth_to_surface` and `growth_balance_error`.
- Initial state and surfaces: `E_ref`, `c_bulk_init`, `c_bulk_T_init`, `symmetric`, `EFs_left/right` and `mu_surface_left/right`.
- Solver statistics: `nsteps`, `nrejected`, `nfailed`, `n_positivity_retries`, `n_factorizations`, `nodes_inserted/removed`, `step_stats` and `wall_time`.

The species order of `C` and the family order of `Cfam` are those of `kinetic_species(defects, conditions, conditions.T_anneal)` (`names`, `fam_names`).

## Results viewer (`D3RP_results_viewer`)

A window for exploring a KROGER.D3RP1D or KROGER.D3RP1D_TD run:

```matlab
D3RP_results_viewer                                     % empty; "Open results..." loads a .mat file
D3RP_results_viewer('D3RP_Ga2O3_T1273K_....mat')        % a saved run (D3RP_sol, conditions, defects, rxns)
D3RP_results_viewer(result, conditions, defects, rxns)  % a run in the workspace, e.g. after examples/E22
D3RP_results_viewer(result)                             % everything but the reaction rates
```

The KROGER.D3RP1D window (`KROGER_gui_D3RP`) opens its current run here with "Explore in the results viewer...".

It plots against position (x, or depth below the front surface):

| quantity | curves |
|---|---|
| band diagram | E_C, E_V, E_Fn, E_Fp, and the quasi-Fermi level of every other carrier (e.g. STH) |
| species concentrations | every chargestate and carrier |
| defect family totals | every family |
| currents by species | the conduction current of every species (A/cm², at the cell faces), the displacement current and the total current |
| particle fluxes by species | cm⁻² s⁻¹ at the cell faces; the only record of the transport of neutral species |
| net reaction rates | forward − backward, every reaction (cm⁻³ s⁻¹) |
| gross reaction rates | forward + backward: where a reaction is active even at equilibrium |

and against time: the Schottky reverse leakage (post-processed, and the coupled tunneling current), the charge of each set of interface states, and the left contact barrier with interface states.

- **Times.** The slider picks one output time (curves colored by item). "All output times on one plot, every N" draws every Nth time on one plot: color gives the time (colorbar), line style the item.
- **Curves.** Select any number in the list (Ctrl/Shift-click); "Largest" selects the largest at the last output time.
- **Axes.** Linear or log x and y (log y plots |value| for signed quantities). "x from … to …" and "y from … to …" set either end of either axis; a blank box is automatic, and with only the x range given the automatic y range fits the curves inside it. A value that cannot be used (not a number, ≤ 0 on a log axis, minimum above maximum) is reported and left automatic. "Same axes for all times" fixes the limits to hold every selected curve at every output time, so the slider and the animation do not rescale; typed values replace those ends. Saved images and videos use the same limits.
- **Saving.** "Save image..." writes the current plot (.png, .jpg, .tif, .pdf, .eps, .svg or .fig), drawn in a 1000 × 650-pixel figure and printed at 150 dpi. "Animate" steps through the output times in the window (frames per second; "keep the earlier times" accumulates them), and "Save video..." writes the same animation as .mp4 (MPEG-4), .avi (Motion JPEG) or an animated .gif. The axis limits of a video are fixed over all frames.
- **Reaction rates** are not stored in `D3RP_sol`, so the viewer recomputes them from the stored concentrations at the anneal temperature with the solver's own network (`kinetic_network`, `kinetic_reaction_rates`), when that plot is first chosen (0.2 s for the 269 reactions of a Ga₂O₃ run). This needs the run's `conditions`, `defects` and `rxns`. Near equilibrium a net rate is the small difference of two large rates: net rates below 1e-12 of the gross rate are below the round-off of the stored concentrations and are shown as 0. Precipitate growth and dissolution are not included.
- The plots and files come from functions that can be called from scripts: `D3RP_viewer_plot(axes, quantity, items, times, D3RP_sol, conditions, rates, plot_view)`, `D3RP_viewer_save_image` and `D3RP_viewer_save_video`.

Checked in GNU Octave 8 (Qt): every quantity at one time and at all times, linear and log, the image formats and animated .gif, on E22 and on Ga₂O₃ runs with STH. Octave has no `VideoWriter`, so .mp4 and .avi were not tested there.

## Validation performed (GNU Octave 8, this release)

- **Literature check of the Ga₂O₃ diffusion and reaction parameters (December 2026; see Sources).** The defect and reaction databases rebuilt by the MATLAB builders in Octave equal those of the pyKROGER builders. `E20`: the pair D normal to (001) equals Frodason's fit; with Lee's absolute c-axis V_Ga diffusivity the b-axis prefactor refits to 0.00146 and the effective [010] vacancy D is 0.75, 1.85 and 1.30 × Rock's values. `E11` (10 µm, now run to 1e8 s so that the neutral O vacancies, E_m = 2.6 eV, can drain) passes every check (529 steps in Octave, 556 in Python). The test references that use the Ga₂O₃ database were regenerated with Octave; Python reproduces them with the same step counts, to 1e-12 except at the faster V_Ga front (up to 2.6e-7 in concentration, 4e-9 V).

- **Crystallographic direction and anisotropic diffusion** (`examples/E19_diffusion_direction_Ga2O3.m`, `E05`, `E11`).
  - Miller indices → directions: [010] = (010) normal = b; the (001) normal is 13.83° (β − 90°) from c; [102] lies in the (−201) plane; the (001)/(−201) angle (50.02°) matches the monoclinic interplanar-angle formula.
  - The capture diffusivity equals the ellipsoid-capacitance integral to 2e-16 and the closed-form capacitances of prolate and oblate spheroids (one or two slow axes).
  - n_ref·D·n_ref along each reference direction gives back the database D exactly.
  - With `diffusion_anisotropy_flag = 'Off'` the network (then 205 reactions: kf, kb, D) was bit-identical to the isotropic program on the same database.
  - `kinetic_network_at_T` equals a fresh build in all 48 numeric fields of the model and its reactions (`E05`).
  - `E11` along (001) passes every check (477 steps, 34 full-Newton retries).
- **Frenkel pairs inside complexes** (`complex_frenkel`, 64 reactions). Regenerating the reaction database reproduces the previous 205 reactions exactly. In `E11` the O interstitials now fill the O vacancies of V_Ga1,ib–V_O1 from the surfaces; the healed layer is supply-limited (O_i ~4e7 cm⁻³ in 1 atm O₂, n-type): 0.63 µm deep after 1e7 s normal to (001) (0.25 µm with f = 0), the whole 10 µm wafer by ~3e6 s along [010].
- **Band edges of Arnab et al. (Eg(0) = 5.1 eV, f = 0.40) and per-chargestate vibrational entropy tables** (`examples/E21_vibrational_entropy_tables.m`). With f = 0.40, equilibrium V_Ga at Sn 4.5e18 and 0.02 atm O₂ fall from 1.5e18 below 1400 K to 1.8e16 at 2073 K; with f = 0 they stayed near [Sn]/3 at every temperature. `E11` now starts uncompensated (n ≈ [Sn]) and the anneal brings the centre to its compensated 1273 K equilibrium by V_Ga in-diffusion. `E20` is unchanged: the free-V_Ga fraction does not depend on f or Eg(0), because the pairing reaction conserves charge.
- **Experiment-weighted diffusion** (`examples/E20_vacancy_diffusion_vs_experiments.m`): the pair D normal to (001) equals Frodason's fit; the effective [010] vacancy D is 0.69, 1.76 and 1.26 × Rock's values at 1000, 1050 and 1100 °C.

- After the reaction layer moved to `core` (generic names, current database field names) and precipitate support was added, the full 1 h Ga₂O₃ anneal is bit-identical to the previous release (517 steps, growth 1.38743904 nm), as are the rate constants and the QFL tests.

- **Shared carrier layer.** The rxns-driven model with the carrier list reproduces the previous network exactly: same 205 reactions, identical kf and kb.
  - Over the 1 h anneal the results agree within the time-integration tolerance: growth 1.387439 vs 1.387430 nm, identical bulk E_F, concentrations within 1.4e-3.
  - The difference starts from the lattice-gas STH statistics (STH fill 1.2e-5 of the O sites at 1800 °C).
  - Late in the anneal the step controller took a different path: 517 steps, 52 Newton failures, 2223 LU factorizations and 282 s, against 460, 26, 1463 and 195 s. Runs diverge like this after any small perturbation (full FD vs hybrid did the same). The late-time step control deserves a closer look.
- **Several carriers.** Test list: two CB valleys, one hole band, an STH and an STE with g = 2.
  - The generator builds the expected network: SRH capture for both valleys, two band-to-band paths, intervalley transfer, three self-trapping and three polaron-recombination reactions.
  - With strong degeneracy (δ = 0.27 for electrons, 0.64 for STH, 0.87 for STE) the analytic Jacobian matches finite differences to 9e-7 of the row maximum.
- **Regression.** With the generated `rxns` database, the rxns-driven model reproduces the previous automatic network exactly: 205 reactions, identical kf and kb at 1000 °C and 1800 °C. The full 1 h anneal is bit-identical: profiles, 460 steps, 1.387430 nm growth.
- **Analytic Jacobian.** Matches central finite differences for the symmetric and floating configurations, with and without mediated diffusion (mediated Sn, mediated Ga_i, mediated diffusion-limited reactions). The remaining differences are FD roundoff at ~1e-9 of the row maximum.
- **Mediated diffusion.** A 2 µm slab with Sn mediated by V_Ga2 gives very different Sn surface accumulation at early times (5×10¹⁸ cm⁻³ with mediation vs 6×10²⁰ cm⁻³ without, at 1 µs) and the same equilibrium at long times. Sn is conserved to 3e-15.
- **SQ-draft rxns file.** `SQ_rxns_development/example_rxns.mat` loads (names from indices, defaults filled, stored ΔG flagged as unused).
- **Inputs untouched.** `conditions`, `defects` and `rxns` are unchanged by a run (`isequaln`).
- **Equilibrium limit.** A 0.4 µm slab annealed for 10⁸ s relaxes to thermodynamic equilibrium with the surfaces: flat E_F, uniform μ_Sn (to 1e-5 eV), and every mobile native defect at η = dm·μ_s − qE_F. The exceptions are V_O1 and the V_Ga1,ib–V_O1 divacancy, which stay trapped by the ~4 eV binding energy (trap-limited, physical).
- **650 µm Sn-doped (1e18) wafer, 1000 °C, 1 atm O₂, 1 h.** Start: full quench from 1800 °C at pO₂ = 0.02.
  - The deep bulk reaches E_C − E_F = 1.2198 eV, the same as the separate 0D KROGER-type equilibrium (1.2193 eV).
  - Sn conserved to 9e-16; wafer charge neutral; Ga balance closes to ~1e-5 of the Ga moved.
  - The front surface advances 1.39 nm as V_Ga are injected.
  - Run time: 460 steps, 188 s in Octave (MATLAB is typically faster).
  - With the November 2026 placeholder E_m(V_Ga) = 1.0 eV the V_Ga front crossed the half wafer in ~10³ s (isotropic; along (001) D is 0.94 of that). Along [010] the tensor gives 3.6e-4 of the (001) value at 1273 K.
- **Asymmetric faces** (pO₂ = 1 vs 1e-6 atm, different E_F pinning). The floating potential difference stays ~1e-5 V (conductive wafer). One face grows and the other recedes by ~0.55 nm, with Ga conserved.

## Performance notes

- Each Newton iteration: assembly ~0.03 s plus a banded LU without column permutation (~0.1–0.2 s for 173 nodes × 67 unknowns).
- Chord iterations reuse the factorization, and it is carried across time steps while a0/dt changes by less than `jac_reuse_ratio`.
- The 4-output (column-permuted) LU and backslash were 20× slower at late times. Keep the node-major ordering.
- Conservation is limited by roundoff of the fastest reactions (~eps·rate·t). It is negligible below ~1e5 s of anneal time. `conservation_fixer` keeps Sn exact for longer times.

## Coding conventions

- One statement per line, no commas on the first line of blocks, Windows CRLF line endings.
- Function files only (no classdef), so the code also runs in GNU Octave (that is how it was tested).
- Each input quantity has one home (`conditions`, `defects` or `rxns`), is read from there, and is never copied into another struct. Large structs are not nested inside each other, and run-time values are never written into the input structs.
