function D3RP_interface_check_resolved(conditions)
% Refuses conditions that place interfaces (conditions.layer_interfaces) and
% were not built by D3RP_interface_conditions.m.
if ~D3RP_layers_place_interfaces(conditions)
    return
end
isResolved = isfield(conditions, 'layer_interfaces_resolved') && ~isempty(conditions.layer_interfaces_resolved) && conditions.layer_interfaces_resolved;
if ~isResolved
    error('the layers place interfaces (conditions.layer_interfaces): build the conditions of the run with D3RP_interface_conditions(conditions, materials, interfaces)')
end
end
