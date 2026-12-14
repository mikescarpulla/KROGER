function resistance = D3RP_checked_series_resistance(conditions)
% R_s*area (ohm cm^2) for re-checking a finished run, never an error: from
% conditions.bias_series_resistance_ohm and the device area
% (D3RP_device_area.m), else from the old bias_series_resistance_ohm_cm2 of
% an older result, else 0.
% Python twin: pykroger/d3rp/series_resistance.py
% (checked_series_resistance_ohm_cm2).
resistance = 0;
hasOhm = isfield(conditions, 'bias_series_resistance_ohm') && numel(conditions.bias_series_resistance_ohm) == 1 && isfinite(conditions.bias_series_resistance_ohm);
hasOld = isfield(conditions, 'bias_series_resistance_ohm_cm2') && numel(conditions.bias_series_resistance_ohm_cm2) == 1 && isfinite(conditions.bias_series_resistance_ohm_cm2);
if hasOhm
    resistance = double(conditions.bias_series_resistance_ohm)*D3RP_device_area(conditions);
elseif hasOld
    resistance = double(conditions.bias_series_resistance_ohm_cm2);
end
end
