function [defects, rxns] = D3RP_problem_databases(problem, folder, defects, rxns, materials)
% The databases of a D3RP problem definition: those given in memory (not
% [] ), else read from the files it names (defects_file, rxns_file; the
% reaction database raw, as kroger_json_read.m or load reads it).  With
% layers that name their own databases (layers(k).defect_database and
% .reaction_database, files in the problem's folder,
% D3RP_layer_database_resolve.m; a layer's own name, else that of its
% material among materials, as in D3RP_material_table.m): one set of every database the layers use
% (D3RP_layer_database_set.m), returned as defects and as rxns, with the
% problem's databases under the name ''.  A set given as defects is
% returned as it is.
% Python twin: pyKROGER/src/pykroger/d3rp/problem.py (problem_databases).
if nargin < 2 || isempty(folder)
    folder = pwd;
end
if nargin < 3
    defects = [];
end
if nargin < 4
    rxns = [];
end
if nargin < 5
    materials = [];
end
if D3RP_is_layer_database_set(defects)
    rxns = defects;
    return
end
if isempty(defects)
    defects = defects_db_load(local_path(problem.defects_file, folder));
end
if isempty(rxns)
    rxns = local_raw_rxns(local_path(problem.rxns_file, folder));
end
hasLayers = isfield(problem, 'layers') && ~isempty(problem.layers);
if ~hasLayers
    return
end
layer_conditions.layers = problem.layers;
if ~isempty(materials)
    layer_conditions.layer_material_databases = D3RP_material_database_names(problem.layers, materials);
end
if ~D3RP_layers_name_databases(layer_conditions)
    return
end
[defect_names, rxns_names] = D3RP_layer_database_names(layer_conditions);
names = {''};
databases = {defects};
for k = 1:numel(defect_names)
    isNew = ~isempty(defect_names{k}) && ~any(strcmp(names, defect_names{k}));
    if isNew
        names{end + 1} = defect_names{k};
        databases{end + 1} = defects_db_load(local_path(defect_names{k}, folder));
    end
end
reaction_names = {''};
reaction_databases = {rxns};
for k = 1:numel(rxns_names)
    isNew = ~isempty(rxns_names{k}) && ~any(strcmp(reaction_names, rxns_names{k}));
    if isNew
        reaction_names{end + 1} = rxns_names{k};
        reaction_databases{end + 1} = local_raw_rxns(local_path(rxns_names{k}, folder));
    end
end
defects = D3RP_layer_database_set(names, databases, reaction_names, reaction_databases);
rxns = defects;
end


function rxns = local_raw_rxns(file)
% the reaction database of a file as it is stored
[~, ~, extension] = fileparts(file);
if strcmpi(extension, '.json')
    stored = kroger_json_read(file);
else
    stored = load(file);
end
rxns = stored.rxns;
end


function path = local_path(file, folder)
isAbsolute = ~isempty(regexp(file, '^([A-Za-z]:[\\/]|[\\/])', 'once'));
if isAbsolute
    path = file;
    return
end
path = fullfile(folder, file);
end
