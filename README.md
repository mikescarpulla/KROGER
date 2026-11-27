# KROGER2
Program for computing full and partial equilibria of point defects in solids


README

Welcome to KROGER2 in Matlab.  The purpose is extended calculations of defect concentrations, given thermochemistry and computed point defect formation energies.  

## What is new in KROGER2

- **Solvers** (`core/README_fixed_composition.md`): the Fermi level at fixed chemical potentials is found by a bracketed, safeguarded Newton iteration (`EF_solver_flag = 'bracketed_newton'`, default). Fixed element totals and fixed host composition are solved by a Newton iteration on a convex potential (`search_method_flag = 'Newton'`), with a nested-bisection fallback and a linear-programming check that a solution exists.
- **Vibrational entropy**: `vibent_f_S` scales the quantum vibrational entropy from 0 (none) to 1 (full).
- **Reaction kinetics in core**: defect and reaction databases (`defects_db_*`, `rxns_*`), the kinetic network (`kinetic_*`), and precipitates / defect clusters with size distributions (`precips_*`).
- **Kinetic sequential quenching** (`kinetic_SQ/`): a cooling crystal with diffusion to sinks written as reactions, with precipitation.
- **Negative-U centers**: `defects_db_insert_intermediates` adds the metastable middle charge state for one-carrier-at-a-time kinetics.
- **D3RP** (`D3RP/`): 1D drift-diffusion-reaction-Poisson simulation of defects, carriers and self-trapped holes in a wafer during an anneal, with optional precipitates.
- **Loops over input variables** (`core/README_loop_calculations.md`): `KROGER_loop_calculation` sweeps a complete problem over any number of variables (e.g. pO₂ and Sn total, or composition) and saves [T × items × X × Y …] arrays; `KROGER_loop_viewer` is a window for plotting and saving curves and surfaces from them.
- **The KROGER window** (`core/README_gui.md`): `KROGER_gui` opens one main window for the material, defect database, temperatures and the defects to include, and launches the calculation windows: full equilibrium, full quench, constrained equilibrium, variable sweeps, continuous cooling with precipitates, and D3RP profiles vs depth. Each window runs its calculation and analyzes, plots and saves the results.
- **Examples** (`examples/`): scripts that check the solvers and kinetic models against known limits (`run_all_examples`).

The thermochemistry G functions are not distributed with this repository (copyright). Put your own copies on the MATLAB path where a calculation needs T-dependent chemical potentials.

To start: add the `core` folder to the MATLAB path and type `KROGER_gui`.

We are currently working on pythonation of KROGER - the python version is hosted here: https://github.com/mikescarpulla/pyKROGER/

The main calculation engine is "defect_equilibrium_dark_with_frozen.m"

To run a scenario, we build up a "conditions" variable via a script (for now at least), then pass it and the desired defect database file to the calculation engine.  The script for now also handles formatting the output and saving it to disk.  

The example script is "defect_equilibrium_dark_with_frozen_script.m" (or something along those lines - look for "script" in the filename.  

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
