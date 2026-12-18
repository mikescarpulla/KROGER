function names = D3RP_layer_material_names(layer, k)
% The material names of layer k: {} (no material), {name}, or {front, back}
% (a graded layer, grading 'linear').
names = {};
hasMaterial = isfield(layer, 'material') && ~isempty(layer.material);
if ~hasMaterial
    return
end
names = layer.material;
if ischar(names) || isstring(names)
    names = {char(names)};
end
names = reshape(names, 1, []);
isValid = iscell(names) && (numel(names) == 1 || numel(names) == 2) && all(~cellfun(@isempty, names));
if ~isValid
    error('conditions.layers(%d).material must be a material name or a pair {front, back} of names (graded layer)', k)
end
hasGrading = isfield(layer, 'grading') && ~isempty(layer.grading);
if hasGrading && numel(names) == 1
    error('conditions.layers(%d).grading needs two materials (material {front, back})', k)
end
fields = D3RP_material_fields();
if hasGrading && ~any(strcmp(fields.gradings, layer.grading))
    error('conditions.layers(%d).grading must be %s', k, strjoin(fields.gradings, ' or '))
end
end
