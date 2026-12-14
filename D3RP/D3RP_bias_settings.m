function bias = D3RP_bias_settings(conditions)
% Step control of the source voltage of KROGER.D3RP1D_TD (derived from the
% conditions; the protocol itself is read by D3RP_bias_voltage.m):
%   bias.breakpoints, bias.jump_times  times the steps land on / steps of V
%   bias.dV_max      largest change of V per time step (conditions.bias_dV_max, default 0.01 V)
%   bias.dt_max      largest time step (conditions.bias_dt_max_s; default
%                    1/50 period for 'sine', Inf otherwise)
%   bias.series_resistance  R_s*area (ohm cm^2) of D3RP_series_resistance.m:
%                    conditions.bias_series_resistance_ohm (ohm, required, no
%                    default) times conditions.device_area_cm2 (1 cm^2 when
%                    not given)
%   bias.device_area, bias.device_area_given  D3RP_device_area.m
bias.dV_max = 0.01;
if isfield(conditions, 'bias_dV_max')
    bias.dV_max = conditions.bias_dV_max;
end
bias.series_resistance = D3RP_series_resistance(conditions);
[bias.device_area, bias.device_area_given] = D3RP_device_area(conditions);
bias.dt_max = Inf;
bias.jump_times = zeros(1, 0);
hasFunction = isfield(conditions, 'bias_function');
if hasFunction
    bias.breakpoints = zeros(1, 0);
    if isfield(conditions, 'bias_breakpoints_s')
        bias.breakpoints = reshape(conditions.bias_breakpoints_s, 1, []);
    end
    isSine = ischar(conditions.bias_function) && strcmp(conditions.bias_function, 'sine');
    if isSine
        bias.dt_max = 1/(50*conditions.bias_sine_frequency_Hz);
    end
else
    times = reshape(conditions.bias_times_s, 1, []);
    if numel(times) ~= numel(conditions.bias_voltages_V) || isempty(times)
        error('KROGER.D3RP1D_TD: bias_times_s and bias_voltages_V need the same (nonzero) length')
    end
    if any(diff(times) < 0)
        error('KROGER.D3RP1D_TD: bias_times_s must not decrease')
    end
    bias.breakpoints = unique(times);
    repeated = [false, diff(times) == 0];
    bias.jump_times = times(repeated);
end
if isfield(conditions, 'bias_dt_max_s')
    bias.dt_max = conditions.bias_dt_max_s;
end
end
