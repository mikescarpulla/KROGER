function errors = D3RP_series_resistance_problems(conditions)
% Error messages about the series resistance and the device area of a
% D3RP1D_TD run (an empty cell array when both are fine).  Every run states
% the series resistance of its external circuit in ohms,
% conditions.bias_series_resistance_ohm (0 for none; no default); the device
% area conditions.device_area_cm2 (cm^2) must be positive when given; the old
% input bias_series_resistance_ohm_cm2 is refused, with the conversion.
% Python twin: pykroger/d3rp/series_resistance.py (series_resistance_problems).
errors = cell(1, 0);
if isfield(conditions, 'bias_series_resistance_ohm_cm2')
    errors{end+1} = 'conditions.bias_series_resistance_ohm_cm2 is no longer an input: give the series resistance in ohms as bias_series_resistance_ohm (ohm = ohm cm2 / device area in cm2) and the device area as device_area_cm2';
end
resistance = local_value(conditions, 'bias_series_resistance_ohm');
if isempty(resistance)
    errors{end+1} = 'the series resistance conditions.bias_series_resistance_ohm (ohm, of the external circuit) is missing: every D3RP1D_TD run states it (0 for none)';
elseif ~(isfinite(resistance) && resistance >= 0)
    errors{end+1} = 'conditions.bias_series_resistance_ohm (the series resistance) must be one finite number, zero or positive';
end
area = local_value(conditions, 'device_area_cm2');
if ~isempty(area) && ~(isfinite(area) && area > 0)
    errors{end+1} = 'conditions.device_area_cm2 (the device area) must be one positive number';
end
end


function value = local_value(conditions, field)
% scalar value of a field: [] when absent or empty, NaN when not one number
value = [];
if ~isfield(conditions, field) || isempty(conditions.(field))
    return
end
values = double(conditions.(field));
value = NaN;
if numel(values) == 1
    value = values;
end
end
