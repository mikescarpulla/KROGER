function [times, voltages] = D3RP_bias_table_cyclic_sweep(V_start, V_turns, scan_rate_V_s, cycles, t_start, hold_start_s)
% Piecewise-linear table (times, voltages) of a cyclic sweep at constant
% scan rate for KROGER.D3RP1D_TD: V_start -> V_turns(1) -> V_turns(2) -> ...
% -> V_start, repeated cycles times (default 1), after an optional hold at
% V_start (hold_start_s, default 0), starting at t_start (default 0).
if nargin < 4
    cycles = 1;
end
if nargin < 5
    t_start = 0;
end
if nargin < 6
    hold_start_s = 0;
end
corners = [V_start, reshape(V_turns, 1, []), V_start];
times = t_start;
voltages = V_start;
if hold_start_s > 0
    times(end+1) = t_start + hold_start_s;
    voltages(end+1) = V_start;
end
for cycle = 1:cycles
    for k = 2:numel(corners)
        times(end+1) = times(end) + abs(corners(k) - voltages(end))/scan_rate_V_s;
        voltages(end+1) = corners(k);
    end
end
end
