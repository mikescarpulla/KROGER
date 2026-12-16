function pieces = D3RP_temperature_ramp_pieces(stage)
% Temperature that changes during a stage of a D3RP problem (off by
% default): the stage fields T_anneal_times_s and T_anneal, a
% piecewise-linear table of the temperature against the time from the start
% of the stage (held at its end values outside the table; a time listed
% twice is a step, left-continuous; D3RP_table_value.m), and
% T_anneal_dT_max_K (default 1 K); a stage T_anneal with no times runs the
% stage at that one temperature (D3RP_temperature_ramp_table.m).  T_anneal
% is the same name as the material's temperature (the default of every
% stage) and as the 0D kinetics' temperature (KROGER.DK).  The old names
% temperature_times_s, temperature_K and temperature_dT_max_K still work,
% with a note (warning D3RP:temperature:old_name).
% D3RP_problem_run.m runs such a stage as consecutive pieces, each a
% KROGER.D3RP1D_TD run at one temperature: the mean of the table over the
% piece, with the pieces cut at the table's times and short enough that the
% temperature changes by at most T_anneal_dT_max_K over each.  Every
% quantity that depends on the temperature is then evaluated at that
% piece's temperature, and each piece starts from the last profile of the
% one before, with the bulk Fermi level of its own temperature at the ohmic
% faces (run_options.keep_start_reference = false).  The drive tables are
% cut to each piece (D3RP_temperature_ramp_window.m).  A stage without its
% own T_anneal runs at conditions.T_anneal.
% Returns a struct array with t_from, t_to (s from the start of the stage)
% and T_K.  Python: pykroger.d3rp.temperature_ramp.temperature_pieces.
duration = max(stage.output_times_s);
table = D3RP_temperature_ramp_table(stage);
if strcmp(table.names{1}, 'temperature_times_s')
    warning('D3RP:temperature:old_name', 'D3RP: the stage fields temperature_times_s, temperature_K and temperature_dT_max_K still work, but the shared names are T_anneal_times_s, T_anneal and T_anneal_dT_max_K (the names the 0D kinetics read too)')
end
times = table.times;
values = table.T;
step = 1;
if ~isempty(table.dT_max)
    step = double(table.dT_max);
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
