function problem = D3RP_problem_from_conditions(conditions, stages, defects_file, rxns_file, name, description, material_files, interface_files)
% A D3RP problem definition (struct) from a conditions struct, the stages of
% the time-dependent conditions and the database files, for
% D3RP_problem_save.m.  The conditions fields are sorted into the sections
% of D3RP_problem_sections.m (layers, boundary_conditions,
% initial_conditions, ...); fields of no section go in 'other'.  The run-time
% fields of a single run (t_out, bias_*, light_*) belong in the stages and
% are refused here.
%   stages        struct array, one entry per stage (D3RP_problem_run.m):
%                 name, output_times_s (the stage's t_out, from its own start
%                 at 0), optional add_at_start (species, concentrations_cm3,
%                 x_from_um, x_to_um: concentrations added at the start of
%                 the stage), bias_times_s and bias_voltages_V (from the
%                 stage's start) and the other bias and light fields of
%                 KROGER.D3RP1D_TD
%   defects_file, rxns_file   database files (.mat or .json), relative to the
%                 folder of the problem file or absolute
%   material_files (optional, layers that name materials,
%                 D3RP_material_conditions.m): struct with one field per
%                 material, the name of its file, stored as
%                 problem.material_files; the conditions are those before
%                 D3RP_material_conditions.m
%   interface_files (optional, D3RP_interface_conditions.m): struct with one
%                 field per interface, the name of its file, stored as
%                 problem.interface_files; conditions.layer_interfaces
%                 (where they go) is stored as problem.layer_interfaces
% The problem holds each value once; D3RP_problem_conditions.m builds the
% conditions of a run from it.
if nargin < 5
    name = '';
end
if nargin < 6
    description = '';
end
if nargin < 7
    material_files = [];
end
if nargin < 8
    interface_files = [];
end
isResolved = isfield(conditions, 'layer_materials_T_K') || isfield(conditions, 'layer_interfaces_resolved');
if isResolved
    error('D3RP_problem_from_conditions: give the conditions before D3RP_material_conditions (their layers name the materials; the material values stay in the materials)')
end
sections = D3RP_problem_sections();
problem.format = 'KROGER D3RP problem 1';
problem.name = name;
problem.description = description;
problem.solver = 'D3RP1D_TD';
problem.defects_file = defects_file;
problem.rxns_file = rxns_file;
if ~isempty(material_files)
    problem.material_files = material_files;
end
if ~isempty(interface_files)
    problem.interface_files = interface_files;
end
section_names = {'material', 'kinetics', 'boundary_conditions', 'initial_conditions', 'mesh'};
for s = 1:numel(section_names)
    problem.(section_names{s}) = struct();
end
problem.layers = [];
problem.solver_settings = struct();
problem.other = struct();
names = fieldnames(conditions);
for k = 1:numel(names)
    field = names{k};
    value = conditions.(field);
    if any(strcmp(sections.constants, field))
        continue
    end
    if strcmp(field, 'layers')
        problem.layers = value;
        continue
    end
    if strcmp(field, 'layer_interfaces')
        problem.layer_interfaces = value;
        continue
    end
    if strcmp(field, 'solver')
        problem.solver_settings = value;
        continue
    end
    isStageField = strcmp(field, 't_out') || (any(strcmp(sections.stage, field)) && ~any(strcmp(sections.material, field)));
    if isStageField
        error('D3RP_problem_from_conditions: conditions.%s is a time-dependent condition; put it in a stage', field)
    end
    placed = false;
    for s = 1:numel(section_names)
        if any(strcmp(sections.(section_names{s}), field))
            problem.(section_names{s}).(field) = value;
            placed = true;
            break
        end
    end
    if ~placed
        problem.other.(field) = value;
    end
end
problem.stages = stages;
end
