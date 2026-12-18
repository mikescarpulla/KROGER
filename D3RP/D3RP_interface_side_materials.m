function [front, back] = D3RP_interface_side_materials(conditions, boundary)
% The material names on the front and back side of a boundary (the number of
% layers in front of it); '' outside the wafer.
source = D3RP_interface_list(conditions.layers);
front = '';
back = '';
if boundary > 0
    names = D3RP_layer_material_names(source{boundary}, boundary);
    front = names{end};
end
if boundary < numel(source)
    names = D3RP_layer_material_names(source{boundary + 1}, boundary + 1);
    back = names{1};
end
end
