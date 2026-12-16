function pieces = D3RP_temperature_ramp_pieces(stage)
% Temperature that changes during a stage of a D3RP problem (off by
% default): the stage fields temperature_times_s and temperature_K, a
% piecewise-linear table of the temperature against the time from the start
% of the stage (held at its end values outside the table; a time listed
% twice is a step, left-continuous; D3RP_table_value.m), and
% temperature_dT_max_K (default 1 K).
% D3RP_problem_run.m runs such a stage as consecutive pieces, each a
% KROGER.D3RP1D_TD run at one temperature: the mean of the table over the
% piece, with the pieces cut at the table's times and short enough that the
% temperature changes by at most temperature_dT_max_K over each.  Every
% quantity that depends on the temperature is then evaluated at that
% piece's temperature, and each piece starts from the last profile of the
% one before, with the bulk Fermi level of its own temperature at the ohmic
% faces (run_options.keep_start_reference = false).  The drive tables are
% cut to each piece (D3RP_temperature_ramp_window.m).  A stage without the
% table runs at conditions.T_anneal.
% Returns a struct array with t_from, t_to (s from the start of the stage)
% and T_K.  Python: pykroger.d3rp.temperature_ramp.temperature_pieces.
duration = max(stage.output_times_s);
times = double(stage.temperature_times_s(:));
values = double(stage.temperature_K(:));
step = 1;
if isfield(stage, 'temperature_dT_max_K')
    step = double(stage.temperature_dT_max_K);
end
breakpoints = unique(times');
breakpoints = breakpoints(breakpoints > 0 & breakpoints < duration*(1 - 1e-12));
cuts = [0, breakpoints, duration];
pieces = struct('t_from', {}, 't_to', {}, 'T_K', {});
for c = 1:numel(cuts) - 1
    a = cuts(c);
    b = cuts(c + 1);
    change = abs(D3RP_table_value(times, values, b) - D3RP_table_value(times, values, a, 'after'));
    n = max(1, ceil(change/step - 1e-9));
    edges = linspace(a, b, n + 1);
    for j = 1:n
        tFrom = edges(j);
        tTo = edges(j + 1);
        meanT = 0.5*(D3RP_table_value(times, values, tFrom, 'after') + D3RP_table_value(times, values, tTo));
        pieces(end+1) = struct('t_from', tFrom, 't_to', tTo, 'T_K', meanT);
    end
end
end
