# Looping KROGER calculations and viewing the results

`KROGER_loop_calculation` runs a series of 0D KROGER calculations over one or more input variables and saves every solution with the inputs of the run. `KROGER_loop_viewer` is a window for looking at those results and saving lower-dimensional data sets from them. Both work for any material.

## Running a loop

1. Set up a complete KROGER problem (`conditions`, `defects`), as for `defect_equilibrium_dark`. Its temperature vector `conditions.T_equilibrium` becomes the first dimension of every result.
2. Describe each looped variable X, Y, Z, … (outermost first) in a struct array:

| field | meaning |
|---|---|
| `name`, `units` | labels, e.g. `'pO2'`, `'atm'` |
| `values` | the values to sweep |
| `apply` | a function `conditions = apply(conditions, defects, value)` that turns a value into a complete problem, e.g. `KROGER_Ga2O3_set_pO2` or `KROGER_CdTe_set_stoichiometry` |
| `field`, `index` | instead of `apply`: set `conditions.(field)(index) = value`, e.g. `field = 'fixed_conc_values'`, `index` = the Sn column for a Sn total |

3. Call `results = KROGER_loop_calculation(conditions, defects, loop_variables, options)`. The options are:
   - `grouping`: a defect grouping, given as a grouping `.mat` file such as `Ga2O3_grouping_defects.mat`, or a struct from `defect_groups_from_patterns`.
   - `fullquench_flag`: `'On'` by default.
   - `save_file`: the `.mat` file to save the results to.
   - `quiet_flag`: `'On'` suppresses the progress lines.

The loops run through `matlab_variable_depth_nested_for_loop`, so any number of variables works.

## Results

Every table is an array of size `[num_T, num_items, num_X, num_Y, …]`. Each loop variable adds one dimension.

| table | items |
|---|---|
| `results.equilibrium.cs`, `results.fullquench.cs` | chargestates |
| `.defects` | defect totals |
| `.groups` | grouped defects (with a grouping) |
| `.carriers` | EF, n, p, sth1, sth2 |
| `.equilibrium.elements` | element totals |

`results.item_names` names the items. `results.dimension_names` (`{'T', X, Y, …}`), `loop_values` and `loop_units` describe the dimensions. `results.ok` marks the points that solved; a failed point holds NaN, with its message in `results.messages`. The inputs are saved too: `conditions`, `loop_variables` (with `apply` functions stored by name) and `options`.

## Reducing and saving

`KROGER_loop_extract(results, stage, table, items, axis_dimensions, fixed_indices)` keeps one or more dimensions as axes and holds the others at chosen values. Dimensions are numbered as in `dimension_names` (1 = T). Several items are summed. For example, total V_Ga vs pO2 at the first T and the second Sn value:

```matlab
curve = KROGER_loop_extract(results, 'equilibrium', 'groups', 'V_Ga', 2, [1 1 2]);
surface = KROGER_loop_extract(results, 'equilibrium', 'groups', 'V_Ga', [2 1], [1 1 2]);   % vs pO2 and T
KROGER_loop_export(curve, 'VGa_vs_pO2.txt');      % ASCII with header lines; .mat also works
```

## The viewer

Run `KROGER_loop_viewer` (or `KROGER_loop_viewer('results.mat')`), then:

1. Load a results file.
2. Choose the stage, the table and the items.
3. Set every dimension to x axis, y axis, or held at one of its values.
4. Plot: one axis draws a curve, two axes a surface. Log scales are optional.
5. Save the plotted data set as `.mat` or text, or copy it to the workspace.

## Worked examples

- `examples/E13_loop_Ga2O3_pO2_and_Sn.m`: β-Ga₂O₃ at 1500–1000 K over pO₂ and the Sn total, with the V_Ga, V_Ga–V_O and V_O groups.
- `examples/E14_loop_CdTe_stoichiometry.m`: CdTe at 1173 and 1073 K over [Te]/([Te]+[Cd]), with the composition fixed by the fixed-composition Newton solver.

## Separate curves and the GUI

`KROGER_loop_extract(results, stage, table, items, axis_dimensions, fixed_indices, combine)` takes a seventh argument:

- `'sum'` (the default) adds the items into one data set;
- `'separate'` keeps one curve or surface per item, with `extracted.separate_items = true`.

`KROGER_loop_viewer` plots each selected item as its own line or surface unless *sum selected items* is ticked. The text export (`KROGER_loop_export`) then writes one column per item, or one matrix per item for surfaces.

Sweeps can be set up and run without a script in `KROGER_gui_sweep`, which is launched from the KROGER main window (`KROGER_gui`; see `core/README_gui.md`).
