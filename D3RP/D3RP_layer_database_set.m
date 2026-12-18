function database_set = D3RP_layer_database_set(defect_names, defect_databases, reaction_names, reaction_databases)
% The set of databases the layers of a 1D wafer name
% (conditions.layers(k).defect_database and .reaction_database), passed to
% KROGER.D3RP1D_TD and KROGER.D3RP1D in place of the defect database and
% the reaction database (format 'KROGER layer databases 1').  The names are
% the ones the layers give (the file names in a problem file); the name ''
% is the problem's database, used by every layer that names none:
%   database_set = D3RP_layer_database_set({'', 'AlGaO.json'}, {ga2o3_defects, algao_defects}, {''}, {ga2o3_rxns});
%   result = KROGER.D3RP1D_TD(conditions, database_set, database_set);
% The reaction databases are the raw ones (rxns_load.m loads them against
% the union defect database).  How the layers share one model:
% D3RP_layer_database_resolve.m.
% Python twin: pyKROGER/src/pykroger/d3rp/layer_databases.py (layer_database_set).
database_set.format = 'KROGER layer databases 1';
database_set.defect_names = cellfun(@char, reshape(defect_names, 1, []), 'UniformOutput', false);
database_set.defect_databases = reshape(defect_databases, 1, []);
database_set.reaction_names = cellfun(@char, reshape(reaction_names, 1, []), 'UniformOutput', false);
database_set.reaction_databases = reshape(reaction_databases, 1, []);
if numel(database_set.defect_names) ~= numel(database_set.defect_databases)
    error('D3RP_layer_database_set: one defect database for each defect database name')
end
if numel(database_set.reaction_names) ~= numel(database_set.reaction_databases)
    error('D3RP_layer_database_set: one reaction database for each reaction database name')
end
end
