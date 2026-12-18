function path = D3RP_material_path(path)
% The file of a material: the path itself, or a bare name (with or without
% .json) in the materials folder of KROGER (next to core and D3RP).
path = char(path);
if exist(path, 'file') == 2
    return
end
root = fileparts(fileparts(mfilename('fullpath')));
candidates = {fullfile(root, 'materials', path), fullfile(root, 'materials', [path, '.json'])};
for k = 1:numel(candidates)
    if exist(candidates{k}, 'file') == 2
        path = candidates{k};
        return
    end
end
error('material file %s not found (nor in the KROGER materials folder)', path)
end
