function resistance = D3RP_series_resistance(conditions)
% Series resistance of the external circuit of KROGER.D3RP1D_TD as the solver
% uses it: R_s*area (ohm cm^2), with R_s = conditions.bias_series_resistance_ohm
% (ohm, required: no default) and the device area of D3RP_device_area.m (1
% cm^2 when not given).  An error when the inputs are missing or wrong
% (D3RP_series_resistance_problems.m).
% Python twin: pykroger/d3rp/series_resistance.py (series_resistance_ohm_cm2).
errors = D3RP_series_resistance_problems(conditions);
if ~isempty(errors)
    error('KROGER.D3RP1D_TD: %s', strjoin(errors, '; '))
end
area = D3RP_device_area(conditions);
resistance = double(conditions.bias_series_resistance_ohm)*area;
end
