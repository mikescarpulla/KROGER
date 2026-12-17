function history = D3RP_self_heating_history(results)
% The wafer temperature of the pieces of a D3RP_problem_run.m run with
% self-heating (D3RP_self_heating_setup.m): a struct with t_s (from the
% start of the run) and T_K at the ends of the pieces, and per piece
% t_from_s, t_to_s, T_run_K, electrical_power_W, other_power_W and
% sink_T_K.  Python: self_heating.self_heating_history.
t = [];
T = [];
rows = zeros(0, 6);
for k = 1:numel(results)
    result = results{k};
    if ~isfield(result, 'self_heating') || isempty(result.self_heating)
        continue
    end
    record = result.self_heating;
    start = result.stage_start_s - record.t_from_s;
    if isempty(t)
        t(end+1) = start + record.t_from_s;
        T(end+1) = record.T_start_K;
    end
    t(end+1) = start + record.t_to_s;
    T(end+1) = record.T_end_K;
    rows(end+1, :) = [start + record.t_from_s, start + record.t_to_s, record.T_run_K, record.electrical_power_W, record.other_power_W, record.sink_T_K];
end
history.t_s = t;
history.T_K = T;
history.t_from_s = rows(:, 1)';
history.t_to_s = rows(:, 2)';
history.T_run_K = rows(:, 3)';
history.electrical_power_W = rows(:, 4)';
history.other_power_W = rows(:, 5)';
history.sink_T_K = rows(:, 6)';
end
