function [times, voltages, measurement_times] = D3RP_bias_table_staircase(V_start, V_end, n_steps, step_duration_s, t_first_s)
% Staircase J-V protocol for KROGER.D3RP1D_TD (the I-V schedule of the ASU
% PVRD-FASP solver, measured from a snapshot of a previous run): V_start
% until t_first_s (default step_duration_s), then n_steps equal steps to
% V_end, each held step_duration_s.  Returns the table (times, voltages) and
% measurement_times, the end of every hold (V_start and each step), where
% the quasi-steady current is read (left-continuous: the value before the
% next step).
if nargin < 5
    t_first_s = step_duration_s;
end
stepTimes = t_first_s + step_duration_s*(0:n_steps-1);
stepValues = V_start + (V_end - V_start)*(1:n_steps)/n_steps;
[times, voltages] = D3RP_bias_table_steps(stepTimes, stepValues, V_start);
finalTime = stepTimes(end) + step_duration_s;
times(end+1) = finalTime;
voltages(end+1) = V_end;
measurement_times = [stepTimes, finalTime];
end
