function out = D3RP_temperature_ramp_window(stage, piece, isFirst, name)
% The stage of one piece of a stage with a temperature table
% (D3RP_temperature_ramp_pieces.m): the stage's fields without the
% temperature fields, with its drive tables (bias_times_s and
% bias_voltages_V, light_times_s and light_factors, the times_s and factors
% of defect_generation, bias_breakpoints_s) cut to the piece and shifted to
% its start (exact: the same values at every time of the piece, steps
% included), its output times inside the piece and its end, add_at_start
% only in the first piece, and the name.  Python:
% pykroger.d3rp.temperature_ramp.window_stage.
tFrom = piece.t_from;
tTo = piece.t_to;
out = stage;
temperatureFields = D3RP_temperature_ramp_fields();
for k = 1:numel(temperatureFields)
    if isfield(out, temperatureFields{k})
        out = rmfield(out, temperatureFields{k});
    end
end
tables = {'bias_times_s', 'bias_voltages_V'; 'light_times_s', 'light_factors'};
for k = 1:size(tables, 1)
    hasTable = isfield(stage, tables{k, 1}) && isfield(stage, tables{k, 2}) && ~isempty(stage.(tables{k, 1}));
    if hasTable
        [out.(tables{k, 1}), out.(tables{k, 2})] = local_window(stage.(tables{k, 1}), stage.(tables{k, 2}), tFrom, tTo);
    end
end
if isfield(stage, 'bias_breakpoints_s') && ~isempty(stage.bias_breakpoints_s)
    points = stage.bias_breakpoints_s(:)';
    out.bias_breakpoints_s = points(points > tFrom & points < tTo) - tFrom;
end
if isfield(stage, 'defect_generation') && ~isempty(stage.defect_generation)
    entries = stage.defect_generation;
    if iscell(entries)
        for k = 1:numel(entries)
            entries{k} = local_window_entry(entries{k}, tFrom, tTo);
        end
    else
        windowed = cell(1, numel(entries));
        for k = 1:numel(entries)
            windowed{k} = local_window_entry(entries(k), tFrom, tTo);
        end
        if numel(windowed) == 1
            entries = windowed{1};
        else
            entries = windowed;
        end
    end
    out.defect_generation = entries;
end
outputs = stage.output_times_s(:)';
tol = 1e-12*max(tTo, 1e-30);
inside = outputs(outputs > tFrom + tol & outputs < tTo - tol) - tFrom;
out.output_times_s = [inside, tTo - tFrom];
if ~isFirst && isfield(out, 'add_at_start')
    out = rmfield(out, 'add_at_start');
end
out.name = name;
end

function entry = local_window_entry(entry, tFrom, tTo)
if isfield(entry, 'times_s') && ~isempty(entry.times_s)
    factors = NaN;
    if isfield(entry, 'factors')
        factors = entry.factors;
    end
    [entry.times_s, entry.factors] = local_window(entry.times_s, factors, tFrom, tTo);
end
end

function [newTimes, newValues] = local_window(times, values, tFrom, tTo)
% the table on [tFrom, tTo], shifted to start at 0
times = double(times(:)');
values = double(values(:)');
tol = 1e-12*max(abs(tTo), 1e-30);
newTimes = 0;
newValues = D3RP_table_value(times, values, tFrom, 'after');
for k = 1:numel(times)
    if times(k) > tFrom + tol && times(k) < tTo - tol
        newTimes(end+1) = times(k) - tFrom;
        newValues(end+1) = values(k);
    end
end
newTimes(end+1) = tTo - tFrom;
newValues(end+1) = D3RP_table_value(times, values, tTo);
end
