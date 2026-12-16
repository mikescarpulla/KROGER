function isOn = D3RP_temperature_ramp_on(stage)
% True when a stage of a problem holds a temperature table
% (temperature_times_s, temperature_K; D3RP_temperature_ramp_pieces.m).
isOn = (isfield(stage, 'temperature_times_s') && ~isempty(stage.temperature_times_s)) || (isfield(stage, 'temperature_K') && ~isempty(stage.temperature_K));
end
