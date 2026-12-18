function interfaces = D3RP_problem_interfaces(problem, folder, interfaces)
% The interfaces of a D3RP problem: the interfaces given (in memory,
% D3RP_interface_table.m), else those of the files of
% problem.interface_files (one field per interface: the name of its file,
% read from folder when relative, D3RP_interface_load.m); {} without either.
if nargin >= 3 && ~isempty(interfaces)
    return
end
interfaces = {};
hasFiles = isfield(problem, 'interface_files') && isstruct(problem.interface_files);
if ~hasFiles
    return
end
keys = fieldnames(problem.interface_files);
for k = 1:numel(keys)
    file = char(problem.interface_files.(keys{k}));
    path = file;
    isAbsolute = ~isempty(regexp(file, '^([A-Za-z]:[\\/]|[\\/])', 'once'));
    if ~isAbsolute && exist(fullfile(folder, file), 'file') == 2
        path = fullfile(folder, file);
    end
    interfaces{end + 1} = D3RP_interface_load(path);
end
end
