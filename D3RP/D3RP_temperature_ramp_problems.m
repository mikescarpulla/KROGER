function errors = D3RP_temperature_ramp_problems(stage)
% Errors of the temperature fields of one stage (D3RP_temperature_ramp_pieces.m;
% an empty cell when none).  Python: temperature_ramp.temperature_problems
% (same messages).
errors = {};
if ~D3RP_temperature_ramp_on(stage)
    return
end
times = NaN;
values = NaN;
if isfield(stage, 'temperature_times_s')
    times = double(stage.temperature_times_s(:));
end
if isfield(stage, 'temperature_K')
    values = double(stage.temperature_K(:));
end
bad = isempty(times) || numel(values) ~= numel(times) || any(~isfinite(times)) || any(diff(times) < 0) || any(~isfinite(values)) || any(values <= 0);
if bad
    errors{end+1} = 'temperature_times_s, temperature_K: nondecreasing times (s) and as many temperatures > 0 (K)';
end
if isfield(stage, 'temperature_dT_max_K')
    step = double(stage.temperature_dT_max_K);
    if numel(step) ~= 1 || ~isfinite(step) || step <= 0
        errors{end+1} = 'temperature_dT_max_K must be one positive number (K)';
    end
end
functionFields = {'bias_function', 'generation_function'};
for k = 1:numel(functionFields)
    field = functionFields{k};
    if isfield(stage, field) && ~isempty(stage.(field))
        errors{end+1} = sprintf('temperature_times_s cannot be used with %s: a function of time cannot be cut into the pieces of the temperature table (give a table instead)', field);
    end
end
if isfield(stage, 'steady_state') && logical(stage.steady_state)
    errors{end+1} = 'temperature_times_s cannot be used in a steady-state stage (steady_state true)';
end
end
