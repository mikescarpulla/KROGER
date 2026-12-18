function report = D3RP_problem_check_files(problem, folder, report, in_memory)
% Checks of a D3RP problem (D3RP_problem_load.m) before its databases are
% loaded: database files it names that do not exist, and per-carrier inputs
% whose length differs from carrier_names (the databases cannot be loaded
% then).  folder holds the relative database files.  Adds to report
% (D3RP_problem_check.m) if given.  in_memory (optional): the fields
% ('defects_file', 'rxns_file', 'material_files', 'interface_files') whose files are replaced
% by variables in memory (D3RP_problem_run.m), not checked.
% pyKROGER: pykroger.d3rp.problem_check.check_files (same messages).
if nargin < 3 || isempty(report)
    report = D3RP_problem_check_new_report();
end
if nargin < 4
    in_memory = {};
end
settings = struct();
sectionNames = {'material', 'boundary_conditions'};
for s = 1:numel(sectionNames)
    hasSection = isfield(problem, sectionNames{s}) && isstruct(problem.(sectionNames{s}));
    if ~hasSection
        continue
    end
    section = problem.(sectionNames{s});
    names = fieldnames(section);
    for k = 1:numel(names)
        settings.(names{k}) = section.(names{k});
    end
end
if isfield(settings, 'carrier_names')
    report = D3RP_problem_check_lengths(settings, [], report);
end
fileFields = {'defects_file', 'rxns_file'};
for f = 1:numel(fileFields)
    field = fileFields{f};
    if any(strcmp(in_memory, field))
        continue
    end
    file = '';
    if isfield(problem, field)
        file = char(problem.(field));
    end
    if isempty(file)
        report.errors{end+1} = sprintf('the problem names no %s: give the database file', field);
        continue
    end
    path = file;
    isAbsolute = ~isempty(regexp(file, '^([A-Za-z]:[\\/]|[\\/])', 'once'));
    if ~isAbsolute
        path = fullfile(folder, file);
    end
    if exist(path, 'file') ~= 2
        report.errors{end+1} = sprintf('%s %s does not exist (looked for %s)', field, file, path);
    end
end
% the databases that layers name (D3RP_layer_database_resolve.m)
hasLayers = isfield(problem, 'layers') && ~isempty(problem.layers);
if hasLayers && ~any(strcmp(in_memory, 'defects_file'))
    layer_conditions.layers = problem.layers;
    layer_files = cell(1, 2);
    [layer_files{1}, layer_files{2}] = D3RP_layer_database_names(layer_conditions);
    layer_fields = {'defect_database', 'reaction_database'};
    for k = 1:numel(layer_files{1})
        for f = 1:2
            file = layer_files{f}{k};
            if isempty(file)
                continue
            end
            path = file;
            isAbsolute = ~isempty(regexp(file, '^([A-Za-z]:[\\/]|[\\/])', 'once'));
            if ~isAbsolute
                path = fullfile(folder, file);
            end
            if exist(path, 'file') ~= 2
                report.errors{end+1} = sprintf('layer %d: %s %s does not exist (looked for %s)', k, layer_fields{f}, file, path);
            end
        end
    end
end
hasMaterialFiles = isfield(problem, 'material_files') && isstruct(problem.material_files);
if hasMaterialFiles && ~any(strcmp(in_memory, 'material_files'))
    keys = fieldnames(problem.material_files);
    for k = 1:numel(keys)
        file = char(problem.material_files.(keys{k}));
        local = file;
        isAbsolute = ~isempty(regexp(file, '^([A-Za-z]:[\\/]|[\\/])', 'once'));
        if ~isAbsolute
            local = fullfile(folder, file);
        end
        isFound = exist(local, 'file') == 2;
        if ~isFound
            try
                D3RP_material_path(file);
                isFound = true;
            catch
                isFound = false;
            end
        end
        if ~isFound
            report.errors{end+1} = sprintf('the material file %s of %s does not exist (looked for %s and in the KROGER materials folder)', file, keys{k}, local);
        end
    end
end
hasInterfaceFiles = isfield(problem, 'interface_files') && isstruct(problem.interface_files);
if hasInterfaceFiles && ~any(strcmp(in_memory, 'interface_files'))
    keys = fieldnames(problem.interface_files);
    for k = 1:numel(keys)
        file = char(problem.interface_files.(keys{k}));
        local = file;
        isAbsolute = ~isempty(regexp(file, '^([A-Za-z]:[\\/]|[\\/])', 'once'));
        if ~isAbsolute
            local = fullfile(folder, file);
        end
        isFound = exist(local, 'file') == 2;
        if ~isFound
            try
                D3RP_interface_path(file);
                isFound = true;
            catch
                isFound = false;
            end
        end
        if ~isFound
            report.errors{end+1} = sprintf('the interface file %s of %s does not exist (looked for %s and in the KROGER interfaces folder)', file, keys{k}, local);
        end
    end
end
hasPlaced = isfield(problem, 'layer_interfaces') && ~isempty(problem.layer_interfaces);
if hasPlaced && ~hasInterfaceFiles && ~any(strcmp(in_memory, 'interface_files'))
    report.errors{end+1} = 'the problem places interfaces (layer_interfaces) and names no interface_files';
end
end
