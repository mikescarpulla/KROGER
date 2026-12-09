# The KROGER window (`KROGER_gui`)

```matlab
addpath('C:\...\KROGER\core')
KROGER_gui
```

The main window defines the problem. Every calculation has its own window, launched from the main window, that runs the calculation and then shows, plots and saves the results. The calculation windows run the same core functions you would call from a script (`KROGER_loop_calculation`, `KROGER.DK`, `KROGER.D3RP1D`), so a run in the GUI and a run from a script give the same results files.

The thermochemistry G functions are not in the repository. The window puts a `G_thermo_files` folder next to `core` on the path if there is one. Otherwise, when **Load the problem** misses a G function (Ga₂O₃ in O₂, for example), the window asks for the folder that holds it, adds it to the path, and remembers it for later sessions as the MATLAB preference `KROGER/G_functions_folder` (`rmpref('KROGER')` forgets it).

## Main window: the problem

| Control | What it sets |
|---|---|
| Material | A material listed in `core/KROGER_materials.m` (β-Ga₂O₃, CdTe), or **Problem from the workspace** (the variables `conditions` and `defects` of the base workspace, for any material) |
| Defect database | The `.mat` files in the material's folder that hold a `defects` struct, or **Browse...** for any other |
| Temperatures | Equilibrium temperatures, as a MATLAB expression (`2100:-200:500`); the chemical potentials are recomputed for them. A range that counts down needs a negative step: `2100:100:500` is empty in MATLAB, and the window says so and suggests `2100:-100:500` |
| Quench T, Nd, Na | Full-quench temperature and shallow donor / acceptor densities (cm⁻³) |
| Load the problem | Calls the material's setup (`KROGER_Ga2O3_default_conditions`, `KROGER_CdTe_default_conditions`) with the temperatures and the database |
| Defects to include | Selected = included. **All**, **None**, and **Add / Remove matching** (a regular expression on the defect names, e.g. `^Ir` or `V_`). Defects that are not selected are fixed at zero concentration in the 0D calculations (`KROGER_set_fixed_defect_concentration`) and left out of the kinetic ones (`conditions.kinetic_defect_list`). The selection decides: a problem from the workspace or a file whose conditions fix defects at zero shows them unselected, and selecting them again releases them |
| Defect groups | The material's default groups (e.g. V_Ga, V_Ga–V_O, V_O for Ga₂O₃), none, or a KROGER grouping file (chosen once and kept for every problem loaded later) |
| To workspace / From workspace | Puts the problem in the workspace as `conditions` and `defects` (edit any field there), and reads it back |
| Save problem... / Open problem... | The problem as a `.mat` file. Opening it restores the material (with its material settings, groups and kinetic windows), the database, the temperatures and the selected defects |

## Calculation windows

| Button | Window | Calculation |
|---|---|---|
| KROGER.EQ: 0D full or partial equilibrium (constraints) problems | `KROGER_gui_equilibrium(..., 'equilibrium')` | `KROGER.EQ` at every temperature, optionally with fixed element totals, fixed defect concentrations and a material setting |
| KROGER.FQ: equilibrium + full quench | `KROGER_gui_equilibrium(..., 'fullquench')` | the same, then `KROGER.FQ` to the quench temperature |
| Variable sweep | `KROGER_gui_sweep` | `KROGER_loop_calculation` over one to three variables |
| KROGER.SQ: continuous cooling | `KROGER_gui_DK(..., 'SQ')` | `KROGER.SQ` through T(t), with precipitates |
| KROGER.DK: defect kinetics | `KROGER_gui_DK(..., 'DK')` | `KROGER.DK` with generation sources and light |
| KROGER.D3RP1D: profiles vs depth | `KROGER_gui_D3RP` (in `D3RP/`) | `KROGER.D3RP1D` anneal of a wafer |
| Open results... | `KROGER_gui_open_results` | opens any saved results file in its window |

### Full or partial equilibrium, and full quench

The settings panel (`KROGER_gui_settings_panel`) applies to every temperature:

- **Material setting:** one value of a material variable, e.g. pO₂ for Ga₂O₃ (`KROGER_Ga2O3_set_pO2`) or [Te]/([Te]+[Cd]) for CdTe (`KROGER_CdTe_set_stoichiometry`). It applies in every mode.
- **Fixed element totals:** tick `fixed` and give the total (cm⁻³). They are solved with the fixed-composition Newton solver (`KROGER_set_fixed_element_total`).
- **Fixed defect concentrations:** tick `fixed` and give the total of all chargestates (cm⁻³). The chargestates share it by their Boltzmann factors.

The element table lists the elements of the included defects (and any element the problem fixes). The tables are what is run, in both modes: a ticked row is fixed at its value and an unticked row equilibrates, also when the problem had fixed it. With nothing ticked (and no material setting) it is full equilibrium. The defects left out in the main window stay out. The run is saved as KROGER loop results with temperature as the only dimension, and it opens in `KROGER_loop_viewer`.

### Results files

Each calculation window has a results file. It starts in the current folder, or in the MATLAB user folder (`userpath`) when the current folder cannot be written to or lies inside the KROGER code folders (results do not belong in the repository): a new MATLAB session on Windows can start in MATLAB's own `bin` folder, which is read-only. The window checks the file before it runs (`KROGER_results_file`), so a long run is not lost at the end because its file cannot be saved. The kinetic windows keep a finished run in the window even if saving it fails.

### Variable sweep

Each row is one loop variable; the first row is the outermost loop. The values are a MATLAB expression, e.g. `logspace(-8, 0, 9)` or `[1e16 1e17 1e18]`. The variable kinds are:

- the material variables (pO₂, [Te]/([Te]+[Cd]), ...);
- **element total** of any element of the included defects;
- **defect concentration** of any included defect;
- **Nd** and **Na**.

The settings panel applies to every point, and a loop variable overrides it. The sweep is saved, then it opens in the viewer. **Analyze saved results...** opens the viewer on an earlier sweep.

### The results viewer (`KROGER_loop_viewer`)

A results file is plotted as soon as it opens: the x axis is the first varying loop variable (else T), on a log scale when it spans two decades or more, with the largest items selected. The item lists leave out items that are zero everywhere (defects left out in the main window, elements without defects).

1. Choose the stage (equilibrium or full quench), the table (chargestates, defects, groups, carriers, elements) and the items.
2. **Each selected item is plotted as its own curve, or its own surface.** Tick *sum selected items* to plot their sum instead, e.g. all V_Ga chargestates.
3. For each dimension (T and each loop variable), choose x axis, y axis, or held at one value. One axis gives curves; two axes give surfaces.
4. Save the plotted data as `.mat`, or as text with one column per item (one matrix per item for surfaces). You can also copy it to the workspace.

### KROGER.SQ: continuous cooling

These are the inputs:

- **Temperature history:** times and temperatures, piecewise linear. *Fill* makes a constant-rate ramp from the three *ramp* fields: T start, T end (K) and the rate (K/s).
- **Output points.**
- **Ambient:** pO₂ for Ga₂O₃, [μ_Cd μ_Te] for CdTe.
- **Closed elements** (elements that cannot leave), with their totals.
- **Sinks:** slab thickness (cm; both faces are sinks, k² = π²/L²) and other sink strength k² (cm⁻², e.g. dislocations).
- **Precipitates:** on or off, seed density and seed size (the seeds stand in for heterogeneous nucleation sites), and the size grid (explicit sizes, largest size, bin ratio).
- **Defects to simulate.**

The problem comes from the material's kinetic setup (`CdTe_kinetic_setup`, `D3RP_Ga2O3_setup`). Its defect database can name defects differently from the main window's 0D database (`V_{Ga1}` in the Ga₂O₃ D3RP database is `V_{GaI}` of the Varley database). The defects left out in the main window are found by their own name or by the 0D name they were built from (`defect_source_names`, `KROGER_kinetic_defects_left_out`), and are unselected here; the problem line says how many. Short field labels have the details as tooltips.

The analysis plots each selected item as its own curve against temperature or time. It is redrawn at once after a run or a load, with the same quantity and items.

- defect families, chargestates and carriers, the Fermi level and element totals (only the elements in the simulated defects), optionally with the **ambient equilibrium** at each T: the state reached when the defects exchange atoms with the ambient, the closed elements at their totals. A thick slab whose defects are immobile or trapped (e.g. V_Ga bound to Sn in Ga₂O₃) does not reach it.
- On a log axis, a quantity that is negative everywhere (an element total dominated by vacancies) is drawn as its magnitude, and the legend says so.
- **precipitate number density (cm⁻³)**, mean radius and atoms held;
- the **precipitate size distribution** at any output time, as a histogram against radius (nm) or size (atoms). The bars give the number per size cell, per unit of size, or per nm of radius.

A results file opened without a kinetic problem (from **Open results...**) also shows the inputs of that run on the left, for reference. The held values under the plot give the time, T, the total density and the mean radius. Every plot is saved as `.mat` or text; a histogram's text file lists the bin centres, the lower and upper edges, and the counts.

### KROGER.DK: defect kinetics

The DK window has the SQ inputs, which set the temperature history (often isothermal), the ambient, the sinks, the precipitates and the defects. A middle column adds three groups of inputs.

**Initial state.** Choose one:

- `equilibrium` at T(1) with the ambient;
- `fullquench`: equilibrium at T init (e.g. the growth temperature) with the ambient, then defect totals frozen and chargestates re-equilibrated at T(1).

You can also choose log-spaced or linear output times.

**Generation sources.** Each row of the table is one source: a name, the species separated by ` + ` (with spaces, e.g. `V_{Cd}^{-2} + Cd_{i,Te}^{+2}`), the coefficients (default all 1), the rate (events cm⁻³ s⁻¹) and the on/off times (equal times: always on). Each event must carry no net charge. Typical sources:

- radiation damage as Frenkel pairs;
- implanted atoms with their carriers;
- electron-hole pairs `e^{-} + h^{+}`.

**Light.** This needs the dbt optics package on the path. Its inputs are:

- the material's dbt params function (`CdTe_dbt_params`), which holds the bands, a reference trap and the spectrum in `params.light`;
- band-to-band generation on or off;
- the trap photoionization transitions, each given as the occupied and the empty chargestate;
- the light's on and off times.

The analysis adds the generation rates and the light intensity to the quantities, and plots against time on a log axis by default. `examples/E16`–`E18` do the same from scripts.

### KROGER.D3RP1D: profiles vs depth

These are the inputs:

- anneal temperature and output times;
- the initial state: `fullquench` (equilibrium at T_init with the growth ambient, then frozen) or `equilibrium`;
- the ambients at the front and back faces;
- elements that cannot leave;
- thickness and mesh;
- mirror symmetry;
- surface exchange (`Dirichlet` or `Robin` with a velocity);
- surface Fermi level;
- surface growth;
- precipitates with seeds and the size grid;
- the defects to simulate.

Fields that the material's kinetic setup already holds are the defaults. As in the SQ window, the defects left out in the main window are unselected, only the elements in the simulated defects are listed, and the plot is redrawn after a run or a load.

The analysis plots each selected item as its own curve:

- **against depth at any output time:** families, chargestates, bands and quasi-Fermi levels, element chemical potentials, **precipitate number density**, mean radius and atoms held;
- **the size distribution** at a chosen depth and time;
- **against time:** depth-integrated family totals, element totals, and the precipitate number density at a chosen depth.

"Explore in the results viewer..." opens the run in `D3RP_results_viewer` (`D3RP/README_D3RP.md`): band diagrams, concentrations, currents and reaction rates vs depth at one or all output times, saved as images, and animations over time saved as videos.

## Adding a material

Add an entry to `core/KROGER_materials.m`. All of its fields are names: folders, functions and files. The entry needs:

- a 0D setup `[conditions, defects] = f(T_list, database_file)`;
- its default database and temperatures;
- default defect groups (regular expressions);
- the material variables (`apply` functions `conditions = f(conditions, defects, value)`);
- optionally a kinetic setup `[conditions, defects, rxns(, precips)] = f()`, with its ambient function and the default ambient.

## Functions behind the windows (usable from scripts)

| Function | Purpose |
|---|---|
| `KROGER_set_fixed_element_total(conditions, defects, names, totals)` | fix (or release with NaN) element totals |
| `KROGER_set_fixed_defect_concentration(conditions, defects, names, values)` | fix defect totals; 0 removes a defect, NaN releases it |
| `KROGER_loop_extract(..., combine)` | `'sum'` (default) or `'separate'`: one curve/surface per item |
| `KROGER_loop_export` | text export: one column per item; histograms with bin edges |
| `KROGER_plot_extracted(axes, extracted, scales)` | the plots of all windows; on a log scale, data that are all zero (e.g. a defect left out) are reported on the axes instead of an empty plot, all-negative curves are drawn as magnitudes, and narrow ranges get readable limits |
| `KROGER_kinetic_defects_left_out(kinetic_defects, excluded_names)` | the defects of a kinetic database that the main window leaves out, matched by name or by `defect_source_names` |
| `KROGER_gui_values(text, label, count)` | reads a number, vector or MATLAB expression typed into a field, with a clear message for an empty range such as `2100:100:500` |
| `KROGER_results_file('default', name)`, `KROGER_results_file('check', file)` | a writable default results file, and the check before a run (also used by `KROGER_loop_calculation` when `options.save_file` is set) |
| `precips_size_grid`, `precips_size_distribution` | size cells (sizes, radii) and the histogram of a precipitate population; `sol.precips_size_grid` (KROGER.DK) and `D3RP_sol.precips_size_grid` hold the grid |

`examples/E15_precipitate_size_distribution.m` shows the size distribution from a script; `examples/E16`–`E18` show KROGER.DK with generation sources and light.

## Testing status

In MATLAB R2025b on Windows, started in MATLAB's `bin` folder as a new session is, every window was driven through its callbacks (114 checks):

- **Main window:** the temperature message for `2100:100:500`; All, None, Add / Remove matching; the groups; problem to and from the workspace; save and load a problem, including one saved earlier.
- **Calculation windows:** full equilibrium, full quench and constrained equilibrium of β-Ga₂O₃ with [Sn] = 3e18 cm⁻³ at pO₂ = 0.2 atm from 2100 to 500 K; release of unticked constraints; refusal of an unwritable results file before the run.
- **Viewer:** every stage and table with one line per selected item, the sum of items, log scales, every dimension held, To workspace, Save .mat and text.
- **Sweep:** pO₂ × Sn total, and the surface plot.
- **Kinetic windows:** KROGER.SQ for Ga₂O₃ and for CdTe with Te precipitates; KROGER.DK for Ga₂O₃ with an e–h pair source and for CdTe with band-to-band light (dbt); KROGER.D3RP1D for a 20 µm Ga₂O₃ wafer. Every quantity was plotted in each.
- **Open results:** each kind of results file.

Earlier, under GNU Octave 8, the same windows were exercised and the data behind each plot were checked against the saved results.
