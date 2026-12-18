function [conditions, defects, rxns] = D3RP_problem_conditions(problem, folder, materials, defects, rxns, interfaces)
% The conditions of a D3RP problem definition (without the time-dependent
% conditions of its stages, D3RP_problem_stage_conditions.m) and its
% databases.  conditions = physical constants (KROGER_physical_constants.m)
% + the fields of every section + the layers + the solver settings over
% D3RP_Set_Solver_Defaults.m.  folder: where relative database files are
% (D3RP_problem_load.m; default the current folder).
% materials, defects, rxns (optional, [] for none): variables in memory used
% in place of the files the problem names: the materials (D3RP_material_table.m;
% else the files of problem.material_files, D3RP_problem_materials.m), the
% defect database (as defects_db_load.m reads it) and the reaction database
% (as rxns_load.m or kroger_json_read.m reads it).  With layers that name
% materials, the conditions are those of D3RP_material_conditions.m at the
% problem's T_anneal; with interfaces placed (problem.layer_interfaces,
% D3RP_interface_conditions.m) those of D3RP_interface_conditions.m, after
% the check of the materials on either side of every interface.
% interfaces (optional): the interfaces in memory (D3RP_interface_table.m;
% else the files of problem.interface_files, D3RP_problem_interfaces.m).
% With layers that name their own databases
% (D3RP_problem_databases.m), defects and rxns are one set of every
% database the layers use (D3RP_layer_database_set.m; the runs load them).
if nargin < 2 || isempty(folder)
    folder = pwd;
end
if nargin < 3
    materials = [];
end
if nargin < 4
    defects = [];
end
if nargin < 5
    rxns = [];
end
if nargin < 6
    interfaces = [];
end
conditions = KROGER_physical_constants();
section_names = {'material', 'kinetics', 'boundary_conditions', 'initial_conditions', 'mesh', 'other'};
for s = 1:numel(section_names)
    hasSection = isfield(problem, section_names{s}) && isstruct(problem.(section_names{s}));
    if ~hasSection
        continue
    end
    section = problem.(section_names{s});
    names = fieldnames(section);
    for k = 1:numel(names)
        conditions.(names{k}) = local_shape(names{k}, section.(names{k}));
    end
end
hasLayers = isfield(problem, 'layers') && ~isempty(problem.layers);
if hasLayers
    conditions.layers = problem.layers;
end
hasPlaced = isfield(problem, 'layer_interfaces') && ~isempty(problem.layer_interfaces);
if hasPlaced
    conditions.layer_interfaces = problem.layer_interfaces;
end
D3RP_Set_Solver_Defaults
if isfield(problem, 'solver_settings') && isstruct(problem.solver_settings)
    names = fieldnames(problem.solver_settings);
    for k = 1:numel(names)
        conditions.solver.(names{k}) = problem.solver_settings.(names{k});
    end
end
table = D3RP_problem_materials(problem, folder, materials);
interface_table = D3RP_problem_interfaces(problem, folder, interfaces);
messages = D3RP_interface_check_materials(conditions, interface_table);
if ~isempty(messages)
    error('the interfaces do not fit the layers:\n  %s', strjoin(messages, '\n  '))
end
conditions = D3RP_interface_conditions(conditions, table, interface_table);
if D3RP_is_layer_database_set(defects)
    rxns = defects;
    return
end
hasFileRxns = isempty(rxns);
[defects, rxns] = D3RP_problem_databases(problem, folder, defects, rxns, table);
if D3RP_is_layer_database_set(defects)
    return
end
if hasFileRxns
    rxns = rxns_load(local_path(problem.rxns_file, folder), defects, conditions);
else
    rxns = rxns_load(rxns, defects, conditions);
end
end


function value = local_shape(name, value)
% JSON lists come back as columns; the conditions vectors are rows, and lists
% of text are cells (a single text in a list field stays a cell)
textListFields = {'carrier_names', 'carrier_kind', 'carrier_band_ref', 'fixed_element_names', 'kinetic_defect_list', 'frozen_species_names', 'EFs_ref', 'schottky_trap_tunneling_reactions', 'trap_field_enhancement_reactions', 'trap_poole_frenkel_reactions', 'schottky_barriers'};
isTextList = any(strcmp(textListFields, name));
if isTextList && ischar(value) && ~strcmp(name, 'EFs_ref')
    value = {value};
end
if isTextList && isnumeric(value) && isempty(value)
    value = {};
end
if iscell(value) && isvector(value)
    value = reshape(value, 1, []);
end
isNumericVector = (isnumeric(value) || islogical(value)) && isvector(value) && numel(value) > 1;
keepColumn = any(strcmp({'num_sites', 'init_user_cbulk', 'precips_init_cells'}, name));
if isNumericVector && ~keepColumn
    value = reshape(value, 1, []);
end
if isNumericVector && keepColumn
    value = value(:);
end
end


function path = local_path(file, folder)
isAbsolute = ~isempty(regexp(file, '^([A-Za-z]:[\\/]|[\\/])', 'once'));
if isAbsolute
    path = file;
    return
end
path = fullfile(folder, file);
end
