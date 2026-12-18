function path = D3RP_interface_path(path)
% The file of an interface: the path itself, or a bare name (with or without
% .json) in the interfaces folder of KROGER (next to core, D3RP and
% materials).
path = char(path);
if exist(path, 'file') == 2
    return
end
root = fileparts(fileparts(mfilename('fullpath')));
candidates = {fullfile(root, 'interfaces', path), fullfile(root, 'interfaces', [path, '.json'])};
for k = 1:numel(candidates)
    if exist(candidates{k}, 'file') == 2
        path = candidates{k};
        return
    end
end
error('interface file %s not found (nor in the KROGER interfaces folder)', path)
end
