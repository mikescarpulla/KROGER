function results = D3RP_problem_run_results(problem, folder, save_file, run_options)
% Runs a D3RP problem (D3RP_problem_run.m) and returns its results record:
% one struct holding complete copies of everything the run used and every
% run it made, so that a calculation can be repeated, or a later one built,
% by copying parts of it back.
%   format             'KROGER D3RP results 1'
%   description        run_options.description, if given
%   problem            the problem definition (sections, layers, stages)
%   materials          the materials the layers name (cell array,
%                      D3RP_material_conditions.m; {} without them)
%   interfaces         the interfaces the layers place (cell array,
%                      D3RP_interface_conditions.m; {} without them)
%   defect_database    the defect database (as defects_db_load.m reads it)
%   reaction_database  the reaction database (before rxns_load.m)
%                      (with layers that name their own databases, both
%                      hold the set of every database the layers use,
%                      D3RP_problem_databases.m)
%   runs               one entry per run (stage, or piece of a stage with a
%                      temperature table or self-heating): result (the
%                      KROGER.D3RP1D_TD result) and conditions (the
%                      conditions of that run)
% folder: where the problem's relative files are (default the current
% folder).  save_file (optional, '' for none): also saves the record as one
% JSON file (kroger_json_write.m; D3RP_results_load.m reads it), refusing an
% existing file unless run_options.overwrite is true.  run_options: as in
% D3RP_problem_run.m (accept_warnings, materials, defects, rxns, interfaces in memory,
% ...), plus save_prefix (one file per stage as well), overwrite and
% description.
% Repeating a run:
%   options = struct('accept_warnings', true, 'materials', {results.materials}, ...
%       'defects', results.defect_database, 'rxns', results.reaction_database, ...
%       'interfaces', {results.interfaces});
%   again = D3RP_problem_run_results(results.problem, '', '', options);
% pyKROGER: pykroger.d3rp.problem.run_problem_results.
if ischar(problem) || isstring(problem)
    [problem, folder] = D3RP_problem_load(char(problem));
end
if nargin < 2 || isempty(folder)
    folder = pwd;
end
if nargin < 3
    save_file = '';
end
if nargin < 4 || isempty(run_options)
    run_options = struct();
end
overwrite = isfield(run_options, 'overwrite') && run_options.overwrite;
if ~isempty(save_file) && exist(save_file, 'file') == 2 && ~overwrite
    error('D3RP_problem_run_results: %s already exists; save under a new name, or set run_options.overwrite to true to replace it', save_file)
end
description = '';
if isfield(run_options, 'description')
    description = run_options.description;
end
save_prefix = '';
if isfield(run_options, 'save_prefix')
    save_prefix = run_options.save_prefix;
end
materials = [];
if isfield(run_options, 'materials')
    materials = run_options.materials;
end
materials = D3RP_problem_materials(problem, folder, materials);
interfaces = [];
if isfield(run_options, 'interfaces')
    interfaces = run_options.interfaces;
end
interfaces = D3RP_problem_interfaces(problem, folder, interfaces);
if ~isfield(run_options, 'defects')
    run_options.defects = [];
end
if ~isfield(run_options, 'rxns')
    run_options.rxns = [];
end
% the databases (with layers that name their own, one set of every database
% the layers use, D3RP_problem_databases.m)
[run_options.defects, run_options.rxns] = D3RP_problem_databases(problem, folder, run_options.defects, run_options.rxns, materials);
run_options.materials = materials;
run_options.interfaces = interfaces;
results.format = 'KROGER D3RP results 1';
results.description = description;
results.problem = problem;
results.materials = {};
results.interfaces = {};
results.defect_database = run_options.defects;
results.reaction_database = run_options.rxns;
run_options = rmfield(run_options, intersect(fieldnames(run_options), {'overwrite', 'description', 'save_prefix'}));
[runs, run_conditions] = D3RP_problem_run(problem, folder, save_prefix, run_options);
if ~isempty(run_conditions)
    results.materials = D3RP_materials_used(run_conditions{1}, materials);
    results.interfaces = D3RP_interfaces_used(run_conditions{1}, interfaces);
end
results.runs = cell(1, numel(runs));
for k = 1:numel(runs)
    results.runs{k} = struct('result', runs{k}, 'conditions', run_conditions{k});
end
if ~isempty(save_file)
    kroger_json_write(save_file, results);
    fprintf('Saved %s\n', save_file);
end
end

