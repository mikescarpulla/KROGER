function point = KROGER_loop_solve_point(conditions, defects, loop_variables, loop_index, options)
% Solves one point of a KROGER loop: applies the loop values
% (KROGER_loop_apply_values), runs defect_equilibrium_dark over the
% temperature vector of the problem and, if options.fullquench_flag is
% 'On', defect_fullquench_dark.  Returns, for each stage (equilibrium,
% fullquench), tables with one row per temperature:
%   cs        num_T x num_cs        chargestate concentrations (cm^-3)
%   defects   num_T x num_defects   defect totals (cm^-3)
%   groups    num_T x num_groups    grouped defects (if options.grouping)
%   carriers  num_T x 5             [EF n p sth1 sth2] (eV, cm^-3)
%   elements  num_T x num_elements  element totals (equilibrium only)
% A point whose solve fails gets NaN tables, point.ok = false and the
% error message in point.message.
num_T = numel(conditions.T_equilibrium);
point.ok = true;
point.message = '';
point_conditions = KROGER_loop_apply_values(conditions, defects, loop_variables, loop_index);
try
    equilibrium = defect_equilibrium_dark(point_conditions, defects);
    point.equilibrium = local_tables(equilibrium, options, true);
    if strcmp(options.fullquench_flag, 'On')
        fullquench = defect_fullquench_dark(equilibrium, point_conditions, defects);
        point.fullquench = local_tables(fullquench, options, false);
    end
catch solve_error
    point.ok = false;
    point.message = solve_error.message;
    point.equilibrium = local_nan_tables(num_T, defects, options, true);
    if strcmp(options.fullquench_flag, 'On')
        point.fullquench = local_nan_tables(num_T, defects, options, false);
    end
end
end


function tables = local_tables(solution, options, isEquilibrium)
tables.cs = solution.cs;
tables.defects = solution.defects;
tables.carriers = [solution.EFn(:) solution.n(:) solution.p(:) solution.sth1(:) solution.sth2(:)];
if options.hasGrouping
    tables.groups = group_defects(solution.defects, options.grouping);
end
if isEquilibrium
    tables.elements = solution.element_totals;
end
end


function tables = local_nan_tables(num_T, defects, options, isEquilibrium)
tables.cs = NaN(num_T, defects.num_cs);
tables.defects = NaN(num_T, defects.num_defects);
tables.carriers = NaN(num_T, 5);
if options.hasGrouping
    tables.groups = NaN(num_T, size(options.grouping.group_together_columns, 1));
end
if isEquilibrium
    tables.elements = NaN(num_T, defects.num_elements);
end
end
