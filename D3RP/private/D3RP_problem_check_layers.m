function layers = D3RP_problem_check_layers(conditions)
% The layers of conditions (struct array or cell, D3RP_layers.m) as a cell of
% structs; an empty cell without layers.
layers = {};
hasLayers = isfield(conditions, 'layers') && ~isempty(conditions.layers);
if ~hasLayers
    return
end
source = conditions.layers;
if iscell(source)
    layers = reshape(source, 1, []);
    return
end
layers = reshape(num2cell(source), 1, []);
end
