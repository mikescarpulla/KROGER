function [defect_names, rxns_names] = D3RP_layer_database_names(conditions)
% The defect database and the reaction database each layer of
% conditions.layers uses (1 x n cells): the name the layer gives in its
% field defect_database or reaction_database, else the name its material
% gives (conditions.layer_material_databases, D3RP_material_conditions.m),
% else '' (the problem's database).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_databases.py (layer_database_names).
source = conditions.layers;
n = numel(source);
defect_names = repmat({''}, 1, n);
rxns_names = repmat({''}, 1, n);
from_materials = {};
if isfield(conditions, 'layer_material_databases')
    from_materials = conditions.layer_material_databases;
end
for k = 1:n
    if iscell(source)
        layer = source{k};
    else
        layer = source(k);
    end
    if ~isempty(from_materials)
        defect_names{k} = local_pair_entry(from_materials, k, 1);
        rxns_names{k} = local_pair_entry(from_materials, k, 2);
    end
    if isfield(layer, 'defect_database') && ~isempty(layer.defect_database)
        defect_names{k} = char(layer.defect_database);
    end
    if isfield(layer, 'reaction_database') && ~isempty(layer.reaction_database)
        rxns_names{k} = char(layer.reaction_database);
    end
end
end


function name = local_pair_entry(pairs, k, m)
% entry m of pair k: a cell of pairs, or an n x 2 cell (as JSON reads it)
if iscell(pairs{1})
    name = pairs{k}{m};
else
    name = pairs{k, m};
end
name = char(name);
end
