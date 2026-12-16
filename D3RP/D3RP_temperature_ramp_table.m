function table = D3RP_temperature_ramp_table(stage)
% The temperature table of a stage (D3RP_temperature_ramp_pieces.m): a
% struct with times (s from the start of the stage), T (K), dT_max (K, or
% empty) and names (the times, temperatures and step field names used).
% The stage fields are T_anneal_times_s, T_anneal and T_anneal_dT_max_K (a
% T_anneal with no times: one temperature from t = 0), the names the 0D
% kinetics read too, or the old temperature_times_s, temperature_K and
% temperature_dT_max_K.  Python:
% pykroger.d3rp.temperature_ramp.stage_temperature_table.
old_names = {'temperature_times_s', 'temperature_K', 'temperature_dT_max_K'};
new_names = {'T_anneal_times_s', 'T_anneal', 'T_anneal_dT_max_K'};
has_old = false;
has_new = false;
for k = 1:3
    has_old = has_old || (isfield(stage, old_names{k}) && ~isempty(stage.(old_names{k})));
    has_new = has_new || (isfield(stage, new_names{k}) && ~isempty(stage.(new_names{k})));
end
table.names = new_names;
if has_old && ~has_new
    table.names = old_names;
end
times_name = table.names{1};
values_name = table.names{2};
step_name = table.names{3};
table.T = NaN;
if isfield(stage, values_name) && ~isempty(stage.(values_name))
    table.T = double(stage.(values_name)(:));
end
if isfield(stage, times_name) && ~isempty(stage.(times_name))
    table.times = double(stage.(times_name)(:));
elseif strcmp(values_name, 'T_anneal') && isscalar(table.T)
    table.times = 0;
else
    table.times = NaN;
end
table.dT_max = [];
if isfield(stage, step_name)
    table.dT_max = stage.(step_name);
end
end
