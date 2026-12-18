function [names, items] = D3RP_material_table(materials)
% The names and the materials of a set of materials: a cell array of
% material structs (D3RP_material_load.m), one material struct, or a
% struct with one material per field.  Each material is known by its
% name (material.name), which layers name (conditions.layers(k).material).
names = {};
items = {};
if isempty(materials)
    return
end
if isstruct(materials) && isscalar(materials) && isfield(materials, 'format') && isfield(materials, 'name')
    items = {materials};
elseif isstruct(materials) && isscalar(materials)
    keys = fieldnames(materials);
    items = cell(1, numel(keys));
    for k = 1:numel(keys)
        items{k} = materials.(keys{k});
    end
elseif iscell(materials)
    items = reshape(materials, 1, []);
else
    error('materials: give a cell array of materials, one material, or a struct with one material per field')
end
names = cell(1, numel(items));
for k = 1:numel(items)
    if ~isfield(items{k}, 'name') || isempty(items{k}.name)
        error('materials: every material needs a name (material.name)')
    end
    names{k} = char(items{k}.name);
    if any(strcmp(names(1:k-1), names{k}))
        error('materials: two materials are named %s', names{k})
    end
end
end
