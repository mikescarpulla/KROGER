function [defect_names, rxns_names] = D3RP_layer_database_names(conditions)
% The defect database and the reaction database each layer of
% conditions.layers uses (1 x n cells): the name the layer gives in its
% field defect_database or reaction_database, else '' (the problem's
% database).  A material file names no database (D3RP_material_load.m).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_databases.py (layer_database_names).
source = conditions.layers;
n = numel(source);
defect_names = repmat({''}, 1, n);
rxns_names = repmat({''}, 1, n);
for k = 1:n
    if iscell(source)
        layer = source{k};
    else
        layer = source(k);
    end
    if isfield(layer, 'defect_database') && ~isempty(layer.defect_database)
        defect_names{k} = char(layer.defect_database);
    end
    if isfield(layer, 'reaction_database') && ~isempty(layer.reaction_database)
        rxns_names{k} = char(layer.reaction_database);
    end
end
end
