function isNamed = D3RP_layers_name_materials(conditions)
% True when the layers of the conditions name materials
% (conditions.layers(k).material, D3RP_material_conditions.m).
isNamed = false;
hasLayers = isfield(conditions, 'layers') && ~isempty(conditions.layers);
if ~hasLayers
    return
end
source = conditions.layers;
for k = 1:numel(source)
    if iscell(source)
        layer = source{k};
    else
        layer = source(k);
    end
    if isfield(layer, 'material') && ~isempty(layer.material)
        isNamed = true;
        return
    end
end
end
