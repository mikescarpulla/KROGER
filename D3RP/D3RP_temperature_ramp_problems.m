function errors = D3RP_temperature_ramp_problems(stage)
% Errors of the temperature fields of one stage (D3RP_temperature_ramp_pieces.m;
% an empty cell when none).  Python: temperature_ramp.temperature_problems
% (same messages).
errors = {};
if ~D3RP_temperature_ramp_on(stage)
    return
end
old_names = {'temperature_times_s', 'temperature_K', 'temperature_dT_max_K'};
new_names = {'T_anneal_times_s', 'T_anneal', 'T_anneal_dT_max_K'};
has_old = false;
has_new = false;
for k = 1:3
    has_old = has_old || (isfield(stage, old_names{k}) && ~isempty(stage.(old_names{k})));
    has_new = has_new || (isfield(stage, new_names{k}) && ~isempty(stage.(new_names{k})));
end
if has_old && has_new
    errors{end+1} = 'give the stage temperature once, as T_anneal, T_anneal_times_s and T_anneal_dT_max_K (temperature_K, temperature_times_s and temperature_dT_max_K are the old names)';
    return
end
table = D3RP_temperature_ramp_table(stage);
times_name = table.names{1};
values_name = table.names{2};
step_name = table.names{3};
times = table.times;
values = table.T;
bad = isempty(times) || numel(values) ~= numel(times) || any(~isfinite(times)) || any(diff(times) < 0) || any(~isfinite(values)) || any(values <= 0);
if bad
    errors{end+1} = sprintf('%s, %s: nondecreasing times (s) and as many temperatures > 0 (K)', times_name, values_name);
end
if ~isempty(table.dT_max)
    step = double(table.dT_max);
    if numel(step) ~= 1 || ~isfinite(step) || step <= 0
        errors{end+1} = sprintf('%s must be one positive number (K)', step_name);
    end
end
function_fields = {'bias_function', 'generation_function'};
for k = 1:numel(function_fields)
    field = function_fields{k};
    if isfield(stage, field) && ~isempty(stage.(field))
        errors{end+1} = sprintf('%s cannot be used with %s: a function of time cannot be cut into the pieces of the temperature table (give a table instead)', times_name, field);
    end
end
if isfield(stage, 'steady_state') && logical(stage.steady_state)
    errors{end+1} = sprintf('%s cannot be used in a steady-state stage (steady_state true)', times_name);
end
end
