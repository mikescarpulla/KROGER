function defects_db_save(file, defects, description)
% Saves a defect database (struct defects, KROGER format) to file:
%   .mat   the struct as variable 'defects' (save -v7), as before
%   .json  plain-text KROGER JSON (kroger_json_write.m), the format shared
%          with pyKROGER: {"format": "KROGER JSON 1", "description": ...,
%          "defects": {...}} with the fields and 1-based indices of the .mat
%          database, NaN/Inf written as "NaN"/"Inf"
% defects_db_load.m reads both (and the KROGER Defect Database Template
% .xlsx layout, defects_db_from_xlsx.m).
if nargin < 3
    description = '';
end
[~, ~, extension] = fileparts(file);
isJson = strcmpi(extension, '.json');
if isJson
    payload.format = 'KROGER JSON 1';
    payload.description = description;
    payload.defects = defects;
    kroger_json_write(file, payload, defects_db_matrix_fields());
    return
end
save(file, 'defects', '-v7');
end
