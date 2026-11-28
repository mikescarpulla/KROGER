function results = KROGER_loop_calculation(conditions, defects, loop_variables, options)
% Runs a series of 0D KROGER calculations looped over one or more input
% variables, stores every solution in arrays with one dimension per loop
% variable, and saves the results with the inputs of the run.
%
% conditions, defects: a complete KROGER problem (as for
%   KROGER.EQ).  Its temperature vector conditions.T_equilibrium
%   is the first dimension of every result (KROGER solves all temperatures
%   in one call).
% loop_variables: struct array, one entry per looped variable X, Y, Z, ...
%   (outermost first), with fields
%     name    label of the variable, e.g. 'pO2' or 'Sn total'
%     values  vector of the values to sweep
%     units   (optional) units, for labels, e.g. 'atm' or 'cm^-3'
%   and either
%     apply   function handle  conditions = apply(conditions, defects, value)
%             that turns a value into a complete problem (e.g.
%             KROGER_Ga2O3_set_pO2 sets mu_Ga and mu_O for a pO2)
%   or
%     field   name of a conditions field to set to the value, with optional
%     index   element(s) of that field to set (e.g. field 'fixed_conc_values',
%             index = the Sn column, for a fixed Sn total)
%   An empty loop_variables runs the single problem (only T as a dimension).
% options (struct, all fields optional):
%     fullquench_flag  'On' (default) also stores the full quench of every point
%     grouping         defect grouping: a struct (group_together_columns,
%                      group_names; see group_defects) or the name of a
%                      grouping .mat file (e.g. Ga2O3_grouping_defects.mat)
%     save_file        .mat file to save the results to ('' = do not save)
%     quiet_flag       'On' suppresses the progress lines
%
% results:
%   T                  num_T x 1 temperatures (K)
%   loop_names, loop_units, loop_values   name, units and values of X, Y, ...
%   dimension_names    {'T', X, Y, ...}: the dimensions after the item index
%   equilibrium, fullquench: tables of size [num_T, num_items, num_X, num_Y, ...]
%     cs        chargestates (num_items = num_cs)
%     defects   defect totals (num_defects)
%     groups    grouped defects (num_groups), if a grouping was given
%     carriers  [EF n p sth1 sth2] (5)
%     elements  element totals (num_elements; equilibrium only)
%   item_names.cs, .defects, .groups, .carriers, .elements: names of the items
%   ok                 [num_X, num_Y, ...] true where the solve succeeded
%   messages           error messages of failed points
%   conditions, loop_variables, options: the inputs of the run
% Example (Ga2O3, pO2 x Sn total): examples/E13_loop_Ga2O3_pO2_and_Sn.m.
% The results are viewed with KROGER_loop_viewer and reduced to 1D/2D data
% with KROGER_loop_extract.
if nargin < 3 || isempty(loop_variables)
    loop_variables = struct('name', {}, 'values', {});
end
if nargin < 4
    options = struct();
end
options = local_default_options(options);
if isempty(conditions.T_equilibrium)
    error('KROGER_loop_calculation: conditions.T_equilibrium holds no temperatures (a range such as 2100:100:500 is empty because its step counts up, away from 500: use 2100:-100:500)')
end
if ~isempty(options.save_file)
    % before the calculation, so that a long run is not lost at the end
    KROGER_results_file('check', options.save_file);
end

%% sizes and holders
num_T = numel(conditions.T_equilibrium);
num_variables = numel(loop_variables);
loop_sizes = ones(1, max(num_variables, 1));
for variable_index = 1:num_variables
    loop_sizes(variable_index) = numel(loop_variables(variable_index).values);
end
num_points = prod(loop_sizes);
stages = {'equilibrium'};
if strcmp(options.fullquench_flag, 'On')
    stages{end+1} = 'fullquench';
end
num_items.cs = defects.num_cs;
num_items.defects = defects.num_defects;
num_items.carriers = 5;
num_items.elements = defects.num_elements;
if options.hasGrouping
    num_items.groups = size(options.grouping.group_together_columns, 1);
end
holder = struct();
for stage_index = 1:numel(stages)
    tables = local_table_names(stages{stage_index}, options);
    for table_index = 1:numel(tables)
        holder.(stages{stage_index}).(tables{table_index}) = zeros(num_T, num_items.(tables{table_index}), num_points);
    end
end
ok = true(num_points, 1);
messages = cell(num_points, 1);

%% the loops (core/matlab_variable_depth_nested_for_loop.m)
point_number = 0;
index_names = cell(1, num_variables);
for variable_index = 1:num_variables
    index_names{variable_index} = sprintf('loop_index_%d', variable_index);
end
inner_commands = {};
if num_variables == 0
    inner_commands{end+1} = 'loop_index = [];';
    inner_commands{end+1} = 'linear_index = 1;';
elseif num_variables == 1
    inner_commands{end+1} = 'loop_index = loop_index_1;';
    inner_commands{end+1} = 'linear_index = loop_index_1;';
else
    inner_commands{end+1} = sprintf('loop_index = [%s];', strjoin(index_names, ' '));
    inner_commands{end+1} = sprintf('linear_index = sub2ind(loop_sizes, %s);', strjoin(index_names, ', '));
end
inner_commands{end+1} = 'point_number = point_number + 1;';
if ~strcmp(options.quiet_flag, 'On')
    inner_commands{end+1} = 'fprintf(''KROGER loop: point %d of %d\n'', point_number, num_points);';
end
inner_commands{end+1} = 'point = KROGER_loop_solve_point(conditions, defects, loop_variables, loop_index, options);';
inner_commands{end+1} = 'ok(linear_index) = point.ok;';
inner_commands{end+1} = 'messages{linear_index} = point.message;';
for stage_index = 1:numel(stages)
    tables = local_table_names(stages{stage_index}, options);
    for table_index = 1:numel(tables)
        inner_commands{end+1} = sprintf('holder.%s.%s(:, :, linear_index) = point.%s.%s;', stages{stage_index}, tables{table_index}, stages{stage_index}, tables{table_index});
    end
end
if num_variables == 0
    loop_index = [];
    linear_index = 1;
    point_number = 1;
    point = KROGER_loop_solve_point(conditions, defects, loop_variables, loop_index, options);
    ok(1) = point.ok;
    messages{1} = point.message;
    for stage_index = 1:numel(stages)
        tables = local_table_names(stages{stage_index}, options);
        for table_index = 1:numel(tables)
            holder.(stages{stage_index}).(tables{table_index})(:, :, 1) = point.(stages{stage_index}).(tables{table_index});
        end
    end
else
    loop_commands.before = cell(1, num_variables);
    loop_commands.before{num_variables} = inner_commands;
    matlab_variable_depth_nested_for_loop(index_names, ones(1, num_variables), loop_sizes(1:num_variables), 1, loop_commands, 'quiet');
end

%% results: reshape the holders to [num_T, num_items, num_X, num_Y, ...]
results.T = conditions.T_equilibrium(:);
results.loop_names = cell(1, num_variables);
results.loop_units = cell(1, num_variables);
results.loop_values = cell(1, num_variables);
for variable_index = 1:num_variables
    results.loop_names{variable_index} = loop_variables(variable_index).name;
    results.loop_units{variable_index} = '';
    hasUnits = isfield(loop_variables, 'units') && ~isempty(loop_variables(variable_index).units);
    if hasUnits
        results.loop_units{variable_index} = loop_variables(variable_index).units;
    end
    results.loop_values{variable_index} = loop_variables(variable_index).values(:);
end
results.dimension_names = [{'T'} results.loop_names];
for stage_index = 1:numel(stages)
    tables = local_table_names(stages{stage_index}, options);
    for table_index = 1:numel(tables)
        table_size = [num_T num_items.(tables{table_index}) loop_sizes(1:num_variables)];
        results.(stages{stage_index}).(tables{table_index}) = reshape(holder.(stages{stage_index}).(tables{table_index}), [table_size 1]);
    end
end
results.item_names.cs = cellstr(defects.cs_names);
results.item_names.defects = cellstr(defects.defect_names);
results.item_names.carriers = {'EF', 'n', 'p', 'sth1', 'sth2'};
results.item_names.elements = cellstr(defects.element_names);
if options.hasGrouping
    results.item_names.groups = cellstr(options.grouping.group_names);
end
results.item_units.cs = 'cm^-3';
results.item_units.defects = 'cm^-3';
results.item_units.groups = 'cm^-3';
results.item_units.carriers = 'eV (EF), cm^-3';
results.item_units.elements = 'cm^-3';
results.ok = reshape(ok, [loop_sizes 1]);
results.messages = messages;
results.conditions = conditions;
% the loop variables as run; apply functions are stored by name (func2str)
% so that the results can be saved and reloaded anywhere
results.loop_variables = loop_variables;
hasApplyField = isfield(loop_variables, 'apply');
for variable_index = 1:num_variables
    if hasApplyField && isa(loop_variables(variable_index).apply, 'function_handle')
        results.loop_variables(variable_index).apply = func2str(loop_variables(variable_index).apply);
    end
end
results.options = options;
if any(~ok)
    warning('KROGER_loop_calculation: %d of %d points failed; their results are NaN (see results.messages)', sum(~ok), num_points)
end
if ~isempty(options.save_file)
    save(options.save_file, 'results', '-v7');
    fprintf('KROGER loop results saved to %s\n', options.save_file);
end
end


function options = local_default_options(options)
if ~isfield(options, 'fullquench_flag')
    options.fullquench_flag = 'On';
end
if ~isfield(options, 'save_file')
    options.save_file = '';
end
if ~isfield(options, 'quiet_flag')
    options.quiet_flag = 'Off';
end
options.hasGrouping = isfield(options, 'grouping') && ~isempty(options.grouping);
if options.hasGrouping && ischar(options.grouping)
    options.grouping = load(options.grouping);
end
end


function tables = local_table_names(stage, options)
tables = {'cs', 'defects', 'carriers'};
if options.hasGrouping
    tables{end+1} = 'groups';
end
if strcmp(stage, 'equilibrium')
    tables{end+1} = 'elements';
end
end
