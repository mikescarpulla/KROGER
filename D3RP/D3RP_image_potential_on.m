function isOn = D3RP_image_potential_on(conditions)
% True when conditions.image_potential_flag is 'On' (default 'Off').
% Python twin: pyKROGER/src/pykroger/d3rp/image_potential.py (image_potential_on).
isOn = false;
if ~isfield(conditions, 'image_potential_flag') || isempty(conditions.image_potential_flag)
    return
end
value = conditions.image_potential_flag;
if ~any(strcmp(value, {'On', 'Off'}))
    error('conditions.image_potential_flag must be ''On'' or ''Off''')
end
isOn = strcmp(value, 'On');
end
