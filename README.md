# KROGER2
Program for computing full and partial equilibria of point defects in solids


README

Welcome to KROGER2 in Matlab.  The purpose is extended calculations of defect concentrations, given thermochemistry and computed point defect formation energies.  

**Documentation:** https://mikescarpulla.github.io/pyKROGER/ covers KROGER and its Python port pyKROGER, with runnable examples. The MATLAB guide is https://mikescarpulla.github.io/pyKROGER/guide/matlab.html

## What is new in KROGER2

- **Solvers** (`core/README_fixed_composition.md`): the Fermi level at fixed chemical potentials is found by a bracketed, safeguarded Newton iteration (`EF_solver_flag = 'bracketed_newton'`, default). Fixed element totals and fixed host composition are solved by a Newton iteration on a convex potential (`search_method_flag = 'Newton'`), with a nested-bisection fallback and a linear-programming check that a solution exists.
- **Vibrational entropy**: `vibent_f_S` scales the quantum vibrational entropy from 0 (none) to 1 (full). Each chargestate can also carry its own formation vibrational entropy vs T, ΔS_vib(T) = S_vib(lattice with one defect) − S_vib(perfect lattice), as a two-column table [T (K), ΔS_vib (k_B)] interpolated as needed (`cs_formation_vibrational_entropy`; set with `defects_db_set_vibrational_entropy`, used by `core/defect_vibrational_TdS.m` in every solver). It replaces the per-atom estimate of that difference for that chargestate (the −T·ΔS_vib term only; the μ·dm term is unchanged), so charge transition levels can move with T beyond what the band-edge split `EcT_fraction` gives. The Ga₂O₃ setups use Eg(0) = 5.1 eV and `EcT_fraction` = 0.40 (Arnab et al.).
- **Reaction kinetics in core**: defect and reaction databases (`defects_db_*`, `rxns_*`), the kinetic network (`kinetic_*`), and precipitates / defect clusters with size distributions (`precips_*`).
- **The solvers as a package** (`core/+KROGER`): `KROGER.EQ` (full equilibrium), `KROGER.FQ` (full quench), `KROGER.DK` (0D defect kinetics) and `KROGER.SQ` (sequential quenching); see `examples/README_DK_SQ.md`.
- **Solver names** (`KROGER.solve`, `core/solver_names.m`, example E26): every problem is 0D or 1D, solved for equilibrium (EQ), steady state (SS), a transient under constant drive (TR) or a time-dependent drive (TD). `KROGER.solve('auto', conditions, defects, rxns)` picks the name from the conditions (`solver_choice`) and runs its engine: 0D.EQ `KROGER.EQ`, 0D.SS `D3RP_qfl_steady_state`, 0D.TR and 0D.TD `KROGER.DK` (or `KROGER.SQ`), 1D.TR `KROGER.D3RP1D` (or D3RP1D-TD with constant drive), 1D.TD `KROGER.D3RP1D_TD`; the results are those of the engine called directly. A given name is checked first (`solver_problems`): TR with a drive that changes warns, a 0D name for a wafer stops. 1D.SS (`conditions.steady_state = true`, `D3RP/D3RP_steady_state.m`, off by default, example E28) starts `KROGER.D3RP1D_TD` from the steady state at the drive of t = 0 (bias and light): the conserved combinations of species (left null space of the stoichiometry, in reduced row echelon form: one law per node for immobile species, one law over the wafer for mobile species with no exchange at the surfaces) are held at their start values; it tries Newton at the full drive, then continuation in the drive, then time integration (a pseudo-transient with a 1 s bias ramp, out to 1e12 s) and a Newton polish (`solver.steady_state_method` 'auto', 'continuation' or 'pseudo-transient'); the run's transient then starts from it; `result.steady_state` says how it was found; electronic interface states are unknowns of the steady equations and Newton solves them directly (example E43); a problem stage may set `steady_state`. 1D.EQ is not built yet. A D3RP problem file may give `solver` as `1D.TD` or `1D.TR` (or `D3RP1D_TD`, as before).
- **Defect kinetics** (`KROGER.DK`): time evolution of carriers, defects and precipitates with sinks, generation sources (radiation damage, ion implantation, electron-hole pairs) and illumination through the trap ↔ band optics package (`dbt_*.m`, github.com/mikescarpulla/optical_bands_trap_transitions). **Sequential quenching** (`KROGER.SQ`) is the DK problem of a crystal cooling from equilibrium, with diffusion to sinks written as reactions.
- **Negative-U centers**: `defects_db_insert_intermediates` adds the metastable middle charge state for one-carrier-at-a-time kinetics.
- **KROGER.D3RP1D** (`core/+KROGER/D3RP1D.m`, helpers and setups in `D3RP/`): 1D drift-diffusion-reaction-Poisson simulation of defects, carriers and self-trapped holes in a wafer during an anneal, with optional precipitates. The depth runs along a crystallographic direction (`conditions.depth_direction`, e.g. `'(001)'`, `'(-201)'`, `'[010]'`), and anisotropic diffusion tensors from the defect database set the fluxes along it and the 3D capture rates.
- **KROGER.D3RP1D results viewer** (`D3RP/D3RP_results_viewer.m`): opens a saved or in-workspace run of KROGER.D3RP1D or KROGER.D3RP1D_TD and plots band diagrams, species and family concentrations, currents and fluxes by species, and net and gross reaction rates vs position, at one output time or at all output times on one plot. Plots save as images; animations over time save as .mp4, .avi or .gif. After example E22: `D3RP_results_viewer(result, conditions, defects, rxns)`.
- **KROGER.D3RP1D-TD** (`core/+KROGER/D3RP1D_TD.m`, called as `KROGER.D3RP1D_TD`): the time-dependent device version of KROGER.D3RP1D: a voltage source (J-V sweeps, steps, sine for impedance and C-V) with series resistance across the wafer, Beer-Lambert light, contact recombination velocities, site exclusion of mobile ions, species frozen in place for measurements on a fixed defect configuration, and the conduction current of every species plus the displacement current. Ideas from Driftfusion and the ASU solvers (PVRD-FASP); see `D3RP/README_D3RP.md` and examples E22-E25.
- **Layered wafers, problem files and JSON databases** (`D3RP/README_D3RP.md`): KROGER.D3RP1D and D3RP1D-TD simulate stacks of layers with their own fixed doping and defect totals (`conditions.layers`); a whole D3RP problem (material, layers, boundary and initial conditions, time-dependent stages) is kept in one plain-text JSON file that MATLAB and pyKROGER both load and run (`D3RP_problem_run`); defect and reaction databases can be stored as plain-text JSON (`defects_db_save`, `rxns_save`; `defects_db_load` and `rxns_load` read .mat, .json and the database spreadsheet template).
- **Loops over input variables** (`core/README_loop_calculations.md`): `KROGER_loop_calculation` sweeps a complete problem over any number of variables (e.g. pO₂ and Sn total, or composition) and saves [T × items × X × Y …] arrays; `KROGER_loop_viewer` is a window for plotting and saving curves and surfaces from them.
- **The KROGER window** (`core/README_gui.md`): `KROGER_gui` opens one main window for the material, defect database, temperatures and the defects to include, and launches the calculation windows: KROGER.EQ full or partial (constrained) equilibrium, KROGER.FQ full quench, variable sweeps, KROGER.SQ continuous cooling, KROGER.DK defect kinetics (generation sources, light), and KROGER.D3RP1D profiles vs depth. Each window runs its calculation and analyzes, plots and saves the results.
- **Defects from doped** (`core/KROGER_doped_converter.m`): opens the pyKROGER converter window, which turns the output of doped (Kavanagh et al.; a `DefectThermodynamics` JSON file) into a KROGER defect database (JSON and .mat, for `defects_db_load`) and a material file (`D3RP_material_load`). It fills in what doped gives (formation energies, charge states, degeneracies, site densities, band gap, permittivity, Nc and Nv), so KROGER's dilute concentrations equal doped's, and asks, with typed and checked fields, for what doped does not give: diffusion D0 and Em (doped computes no migration barriers), the two constituents of each complex and its binding energies against them (doped identifies no complex constituents), and the remaining host values. See https://mikescarpulla.github.io/pyKROGER/ (Importing defects from doped).
- **Defects from DASP** (`core/KROGER_DASP_converter.m`): the same converter window for DASP (Defect and Dopant ab-initio Simulation Package, Shiyou Chen's group). It reads the DASP run folder (`ddc/DefectParams.txt`, `dasp.in`, the TSC chemical potentials, `POSCAR`), turns DASP's formation energies at its two chemical potential points into KROGER formation energies at mu = 0, and asks for what DASP does not give: the composition of any defect whose name it cannot read (DASP stores none), chemical potentials the TSC files leave out, diffusion D0 and Em (DASP computes no migration barriers), and the constituents of each complex with binding energies against them (DASP identifies no complex constituents). See https://mikescarpulla.github.io/pyKROGER/ (Importing defects from DASP).
- **Examples** (`examples/`): scripts that check the solvers and kinetic models against known limits (`run_all_examples`).
- **Problems** (`problems/`): research calculations whose results are reported rather than checked, e.g. `Ga2O3_thick_wafer_kinetics.m` (a 600 µm Sn-doped β-Ga₂O₃ wafer annealed in O₂ from given initial defect contents); see `problems/README_problems.md`.
- **Ga₂O₃ diffusion and reaction parameters checked against the literature** (December 2026): the D3RP databases `Ga2O3_D3RP_*_12082026.mat` take V_Ga and Ga_i diffusivities from Lee, Scarpulla and Ertekin (2024), V_O barriers from Kyrtsos et al. (2017), O_i from McKnight et al. (2025), V_Ga–Sn_Ga pairs from Frodason et al. (2023) and Rock et al. (2024), and the V_Ga relaxation barriers from Frodason et al. (2023); the sources, with DOIs, are listed in `D3RP/README_D3RP.md`.

The thermochemistry G functions are not distributed with this repository (copyright). Put your own copies on the MATLAB path where a calculation needs T-dependent chemical potentials.

To start: add the `core` folder to the MATLAB path and type `KROGER_gui`.

We are currently working on pythonation of KROGER - the python version is hosted here: https://github.com/mikescarpulla/pyKROGER/

The main calculation engines are KROGER.EQ and KROGER.FQ (core/+KROGER/EQ.m, FQ.m; called as KROGER.EQ(conditions, defects))

To run a scenario, we build up a "conditions" variable via a script (for now at least), then pass it and the desired defect database file to the calculation engine.  The script for now also handles formatting the output and saving it to disk.  

The example script is core/KROGER_EQ_FQ_master_script.m (see also the examples folder).  

The defect database is stored in a .mat file that loads "defects" into the workspace.  Defects is a struct so holds all the needed info about the defects and their chargestates - text names, charge, formation energy without Ef and mu terms, which sites the defect uses in the crystal, what elements need to be added or subtracted to make the defect... all that stuff.  

For better or worse, the current script keeps all sorts of things we have done in it as comments - that way we can turn things on and off by commenting/uncommenting.  


To run a scenario - best thing is to load the script into the matlab code editor, then put a debugging stop somewhere and press run.  Then step through each line to see what it is doing (including "step in" to go into the subroutines.  

The current database is "Ga2O3_Varley_all_defecs_new_072924.mat" - when you run the script it will ask you to pick the defect database - double click on this file.  

Then, it will open a dialog box asking you for the filename you want outputs to save into.  Just type a name without an extension - like "junk" and then look in the folder when it is all done.  

Some items are still in development, so ask lots of questions and/or get a demo session with Mike and his students 


Mike Scarpulla
University of Utah
mike.scarpulla@utah.edu
April 15, 2024
