function messages = D3RP_interface_check_materials(conditions, interfaces)
% The messages (cell array of text) of placed interfaces whose materials are
% not those of the layers on either side, or that are not among the
% interfaces given ({} when all fit or none is placed).
% pyKROGER: pykroger.d3rp.interface_files.check_interface_materials.
messages = {};
if ~D3RP_layers_place_interfaces(conditions)
    return
end
if ~D3RP_layers_name_materials(conditions)
    messages = {'conditions.layer_interfaces places interfaces, and the layers name no materials: an interface is checked against the materials of the layers on either side (layers(k).material)'};
    return
end
[names, items] = D3RP_interface_table(interfaces);
count = numel(conditions.layers);
placements = D3RP_interface_placements(conditions);
for m = 1:numel(placements)
    index = find(strcmp(names, placements(m).interface), 1);
    if isempty(index)
        available = 'none';
        if ~isempty(names)
            available = strjoin(names, ', ');
        end
        messages{end + 1} = sprintf('the interface %s is not among the interfaces given (%s)', placements(m).interface, available);
        continue
    end
    [front, back] = D3RP_interface_side_materials(conditions, placements(m).boundary);
    try
        D3RP_interface_orientation(D3RP_interface_check_fields(items{index}, 'interfaces'), front, back, placements(m).boundary, count);
    catch failure
        messages{end + 1} = failure.message;
    end
end
end
