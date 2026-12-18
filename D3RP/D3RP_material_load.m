function material = D3RP_material_load(path)
% Loads a material definition file (format "KROGER material 1", shared with
% pyKROGER: pykroger.d3rp.material_files.load_material) into a struct.
% A script may change any value of the struct in memory (a sweep of the
% band gap, NcRef, ...) and run with it; the run never reads the file
% again.  D3RP_material_save.m writes a changed material to a new file.
% The file holds the material's name, a description, its sources and the
% material properties with their conditions names (D3RP_material_fields.m).
% It names no defect or reaction database: the layers do
% (D3RP_layer_database_names.m).  A bare name is looked up in the KROGER
% materials folder (D3RP_material_path.m).
path = D3RP_material_path(path);
material = kroger_json_read(path);
isMaterial = isfield(material, 'format') && strncmp(material.format, 'KROGER material', 15);
if ~isMaterial
    error('%s is not a material file (format "KROGER material 1")', path)
end
if ~isfield(material, 'name') || isempty(material.name)
    error('%s: a material file needs a name', path)
end
fields = D3RP_material_fields();
given = intersect(fields.database, fieldnames(material), 'stable');
if ~isempty(given)
    error('%s: a material names no database (%s): name the databases on the layer (conditions.layers(k).defect_database, reaction_database), so that one material can be run with different databases', path, strjoin(given, ' and '))
end
known = [fields.material, fields.description];
names = fieldnames(material);
unknown = names(~ismember(names, known));
if ~isempty(unknown)
    error('%s: %s is not a field of a material file (the material properties are %s)', path, strjoin(unknown', ', '), strjoin(fields.material, ', '))
end
for k = 1:numel(names)
    material.(names{k}) = local_shape(names{k}, material.(names{k}), fields);
end
end


function value = local_shape(name, value, fields)
% JSON lists come back as columns; the conditions vectors are rows (num_sites
% a column), and lists of text are cells
isTextList = any(strcmp(fields.text_list, name));
if isTextList && ischar(value)
    value = {value};
end
if iscell(value) && isvector(value)
    value = reshape(value, 1, []);
end
isNumericVector = (isnumeric(value) || islogical(value)) && isvector(value) && numel(value) > 1;
if isNumericVector && strcmp(name, 'num_sites')
    value = value(:);
elseif isNumericVector
    value = reshape(value, 1, []);
end
end
