function [area, given, message] = D3RP_device_area(conditions)
% Device area of a D3RP1D_TD run (cm^2): conditions.device_area_cm2, or 1
% cm^2 when the conditions give none (given = false).  message is the text
% shown then (on the screen, in result.warnings and in the post-run checks).
% Python twin: pykroger/d3rp/series_resistance.py (device_area,
% DEVICE_AREA_MISSING).
message = 'conditions.device_area_cm2 (the device area) is not given, so 1 cm2 is used: the series resistance in ohms then acts as ohm cm2, and the currents in A equal the current densities in A/cm2';
area = 1;
given = false;
value = local_value(conditions, 'device_area_cm2');
if ~isempty(value)
    area = value;
    given = true;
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
