function used = D3RP_materials_used(conditions, materials)
% The materials that the layers of the conditions name (a cell array of
% material structs, in the order the layers first name them).
used = {};
if ~D3RP_layers_name_materials(conditions)
    return
end
[names, items] = D3RP_material_table(materials);
seen = {};
source = conditions.layers;
for k = 1:numel(source)
    if iscell(source)
        layer = source{k};
    else
        layer = source(k);
    end
    layer_names = D3RP_layer_material_names(layer, k);
    for m = 1:numel(layer_names)
        index = find(strcmp(names, layer_names{m}), 1);
        if ~isempty(index) && ~any(strcmp(seen, layer_names{m}))
            seen{end+1} = layer_names{m};
            used{end+1} = items{index};
        end
    end
end
end
