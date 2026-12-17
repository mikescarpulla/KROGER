function isOn = D3RP_self_heating_on(stage)
% True when the stage's self_heating_flag is 'On' (default 'Off';
% D3RP_self_heating_setup.m).  Python: self_heating.self_heating_on.
isOn = isfield(stage, 'self_heating_flag') && ~isempty(stage.self_heating_flag) && strcmp(char(stage.self_heating_flag), 'On');
end
