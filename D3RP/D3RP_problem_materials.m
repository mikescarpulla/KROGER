function materials = D3RP_problem_materials(problem, folder, materials)
% The materials of a D3RP problem: the materials given (in memory,
% D3RP_material_table.m), else those of the files of problem.material_files
% (one field per material: the name of its file, read from folder when
% relative, D3RP_material_load.m); {} without either.
if nargin >= 3 && ~isempty(materials)
    return
end
materials = {};
hasFiles = isfield(problem, 'material_files') && isstruct(problem.material_files);
if ~hasFiles
    return
end
keys = fieldnames(problem.material_files);
for k = 1:numel(keys)
    file = char(problem.material_files.(keys{k}));
    path = file;
    isAbsolute = ~isempty(regexp(file, '^([A-Za-z]:[\\/]|[\\/])', 'once'));
    if ~isAbsolute && exist(fullfile(folder, file), 'file') == 2
        path = fullfile(folder, file);
    end
    material = D3RP_material_load(path);
    materials{end+1} = material;
end
end
