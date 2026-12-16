function [conditions, defects, rxns] = D3RP_problem_conditions(problem, folder)
% The conditions of a D3RP problem definition (without the time-dependent
% conditions of its stages, D3RP_problem_stage_conditions.m) and its
% databases.  conditions = physical constants (KROGER_physical_constants.m)
% + the fields of every section + the layers + the solver settings over
% D3RP_Set_Solver_Defaults.m.  folder: where relative database files are
% (D3RP_problem_load.m; default the current folder).
if nargin < 2
    folder = pwd;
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
D3RP_Set_Solver_Defaults
if isfield(problem, 'solver_settings') && isstruct(problem.solver_settings)
    names = fieldnames(problem.solver_settings);
    for k = 1:numel(names)
        conditions.solver.(names{k}) = problem.solver_settings.(names{k});
    end
end
defects = defects_db_load(local_path(problem.defects_file, folder));
rxns = rxns_load(local_path(problem.rxns_file, folder), defects, conditions);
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
