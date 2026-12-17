function errors = D3RP_self_heating_problems(stage)
% Errors of the self-heating fields of one stage (D3RP_self_heating_setup.m;
% an empty cell when none).  Python: self_heating.self_heating_problems
% (same messages).
errors = {};
fields = D3RP_self_heating_fields();
used = false;
for k = 1:numel(fields)
    used = used || local_given(stage, fields{k});
end
if ~used
    return
end
if local_given(stage, 'self_heating_flag') && ~any(strcmp(char(stage.self_heating_flag), {'On', 'Off'}))
    errors = {'self_heating_flag must be ''On'' or ''Off'''};
    return
end
if ~D3RP_self_heating_on(stage)
    return
end
needed = {'self_heating_thermal_resistance_K_W', 'K/W'; 'self_heating_heat_capacity_J_K', 'J/K'};
for k = 1:size(needed, 1)
    field = needed{k, 1};
    unit = needed{k, 2};
    if ~local_given(stage, field)
        errors{end+1} = sprintf('self-heating needs %s (%s, > 0)', field, unit);
        continue
    end
    value = double(stage.(field));
    if numel(value) ~= 1 || ~isfinite(value) || value <= 0
        errors{end+1} = sprintf('%s must be one positive number (%s)', field, unit);
    end
end
if local_given(stage, 'self_heating_dT_max_K')
    step = double(stage.self_heating_dT_max_K);
    if numel(step) ~= 1 || ~isfinite(step) || step <= 0
        errors{end+1} = 'self_heating_dT_max_K must be one positive number (K)';
    end
end
if local_given(stage, 'self_heating_power_W')
    power = double(stage.self_heating_power_W(:));
    if local_given(stage, 'self_heating_power_times_s')
        times = double(stage.self_heating_power_times_s(:));
        bad = isempty(times) || numel(power) ~= numel(times) || any(~isfinite(times)) || any(diff(times) < 0) || any(~isfinite(power));
        if bad
            errors{end+1} = 'self_heating_power_times_s, self_heating_power_W: nondecreasing times (s) and as many powers (W)';
        end
    elseif numel(power) ~= 1 || ~isfinite(power)
        errors{end+1} = 'self_heating_power_W without self_heating_power_times_s is one power (W)';
    end
elseif local_given(stage, 'self_heating_power_times_s')
    errors{end+1} = 'self_heating_power_times_s needs self_heating_power_W';
end
function_fields = {'bias_function', 'generation_function'};
for k = 1:numel(function_fields)
    field = function_fields{k};
    if isfield(stage, field) && ~isempty(stage.(field))
        errors{end+1} = sprintf('self-heating cannot be used with %s: a function of time cannot be cut into the pieces of the run (give a table instead)', field);
    end
end
if isfield(stage, 'steady_state') && logical(stage.steady_state)
    errors{end+1} = 'self-heating cannot be used in a steady-state stage (steady_state true)';
end
end


function isGiven = local_given(stage, field)
isGiven = isfield(stage, field) && ~isempty(stage.(field));
end
