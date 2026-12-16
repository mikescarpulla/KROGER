function isOn = D3RP_temperature_ramp_on(stage)
% True when a stage of a problem holds a temperature table
% (temperature_times_s, temperature_K; D3RP_temperature_ramp_pieces.m).
names = {'T_anneal', 'T_anneal_times_s', 'temperature_times_s', 'temperature_K'};
isOn = false;
for k = 1:numel(names)
    if isfield(stage, names{k}) && ~isempty(stage.(names{k}))
        isOn = true;
    end
end
end
