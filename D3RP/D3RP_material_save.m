function D3RP_material_save(path, material, overwrite)
% Saves a material (D3RP_material_load.m or D3RP_material_from_conditions.m)
% as a material definition file (format "KROGER material 1",
% kroger_json_write.m).  An existing file is not overwritten unless
% overwrite is true (default false): save a changed material under a new
% name.
% pyKROGER: pykroger.d3rp.material_files.save_material.
if nargin < 3 || isempty(overwrite)
    overwrite = false;
end
if exist(path, 'file') == 2 && ~overwrite
    error('D3RP_material_save: %s already exists; save under a new name, or pass overwrite true to replace it', path)
end
if ~isfield(material, 'name') || isempty(material.name)
    error('D3RP_material_save: the material needs a name (material.name)')
end
fields = D3RP_material_fields();
given = intersect(fields.database, fieldnames(material), 'stable');
if ~isempty(given)
    error('%s: a material names no database (%s): name the databases on the layer (conditions.layers(k).defect_database, reaction_database), so that one material can be run with different databases', 'D3RP_material_save', strjoin(given, ' and '))
end
names = fieldnames(material);
unknown = names(~ismember(names, [fields.material, fields.description]));
if ~isempty(unknown)
    error('D3RP_material_save: %s is not a field of a material', strjoin(unknown', ', '))
end
out.format = 'KROGER material 1';
ordered = [fields.description(2:end), fields.material];
for k = 1:numel(ordered)
    field = ordered{k};
    if isfield(material, field) && ~isempty(material.(field))
        out.(field) = material.(field);
    end
end
kroger_json_write(path, out);
end
