function [times, values] = D3RP_bias_table_steps(step_times_s, step_values, V_initial)
% Table of steps for KROGER.D3RP1D_TD: V_initial (default 0) until
% step_times_s(1), then step_values(k) from step_times_s(k) on
% (instantaneous jumps; also usable for light_times_s, light_factors).
if nargin < 3
    V_initial = 0;
end
times = 0;
values = V_initial;
for k = 1:numel(step_times_s)
    times(end+1) = step_times_s(k);
    values(end+1) = values(end);
    times(end+1) = step_times_s(k);
    values(end+1) = step_values(k);
end
end
