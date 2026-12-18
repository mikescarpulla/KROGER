function used = D3RP_interfaces_used(conditions, interfaces)
% The interfaces that the conditions place (a cell array of interface
% structs, in the order of conditions.layer_interfaces).
used = {};
if ~D3RP_layers_place_interfaces(conditions)
    return
end
[names, items] = D3RP_interface_table(interfaces);
placements = D3RP_interface_placements(conditions);
seen = {};
for m = 1:numel(placements)
    index = find(strcmp(names, placements(m).interface), 1);
    if ~isempty(index) && ~any(strcmp(seen, placements(m).interface))
        seen{end + 1} = placements(m).interface;
        used{end + 1} = items{index};
    end
end
end
