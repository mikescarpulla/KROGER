function isPlaced = D3RP_layers_place_interfaces(conditions)
% True when the conditions place interfaces (conditions.layer_interfaces,
% D3RP_interface_conditions.m).
isPlaced = isfield(conditions, 'layer_interfaces') && ~isempty(conditions.layer_interfaces);
end
