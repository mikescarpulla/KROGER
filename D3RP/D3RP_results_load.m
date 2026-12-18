function results = D3RP_results_load(file)
% Loads a results record saved by D3RP_problem_run_results.m: the problem,
% the materials and interfaces (cell arrays), the databases and every run
% with its conditions.
results = kroger_json_read(file);
isResults = isfield(results, 'format') && strncmp(results.format, 'KROGER D3RP results', 19);
if ~isResults
    error('%s is not a D3RP results record (format "KROGER D3RP results 1")', file)
end
if isstruct(results.materials)
    results.materials = num2cell(results.materials);
end
if ~isfield(results, 'interfaces')
    results.interfaces = {};
end
results.interfaces = D3RP_interface_list(results.interfaces);
for k = 1:numel(results.interfaces)
    results.interfaces{k}.materials = reshape(cellstr(results.interfaces{k}.materials), 1, []);
end
if isstruct(results.runs)
    results.runs = num2cell(results.runs);
end
results.defect_database = local_database_set(results.defect_database);
results.reaction_database = local_database_set(results.reaction_database);
end


function value = local_database_set(value)
% a set of layer databases (D3RP_layer_database_set.m) with cell arrays
if ~D3RP_is_layer_database_set(value)
    return
end
fields = {'defect_names', 'defect_databases', 'reaction_names', 'reaction_databases'};
for k = 1:numel(fields)
    entries = value.(fields{k});
    if isstruct(entries)
        entries = num2cell(entries);
    end
    if ischar(entries)
        entries = {entries};
    end
    value.(fields{k}) = reshape(entries, 1, []);
end
end
