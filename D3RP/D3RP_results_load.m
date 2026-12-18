function results = D3RP_results_load(file)
% Loads a results record saved by D3RP_problem_run_results.m: the problem,
% the materials (cell array), the databases and every run with its
% conditions.
results = kroger_json_read(file);
isResults = isfield(results, 'format') && strncmp(results.format, 'KROGER D3RP results', 19);
if ~isResults
    error('%s is not a D3RP results record (format "KROGER D3RP results 1")', file)
end
if isstruct(results.materials)
    results.materials = num2cell(results.materials);
end
if isstruct(results.runs)
    results.runs = num2cell(results.runs);
end
end
