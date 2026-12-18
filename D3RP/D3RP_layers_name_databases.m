function isNamed = D3RP_layers_name_databases(conditions)
% True when a layer of conditions.layers names a defect database or a
% reaction database (fields defect_database, reaction_database;
% D3RP_layer_database_resolve.m).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_databases.py (layers_name_databases).
isNamed = false;
hasLayers = isfield(conditions, 'layers') && ~isempty(conditions.layers);
if ~hasLayers
    return
end
[defect_names, rxns_names] = D3RP_layer_database_names(conditions);
isNamed = any(~cellfun(@isempty, defect_names)) || any(~cellfun(@isempty, rxns_names));
end
