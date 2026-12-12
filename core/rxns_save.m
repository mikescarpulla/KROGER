function rxns_save(file, rxns, description)
% Saves a reaction database (struct rxns, rxns_finalize.m format) to file:
%   .mat   the struct as variable 'rxns' (save -v7), as before
%   .json  plain-text KROGER JSON (kroger_json_write.m), the format shared
%          with pyKROGER: {"format": "KROGER JSON 1", "description": ...,
%          "rxns": {...}} with the fields and 1-based species codes of the
%          .mat database, NaN/Inf written as "NaN"/"Inf"
% rxns_load.m reads both.
if nargin < 3
    description = '';
end
[~, ~, extension] = fileparts(file);
isJson = strcmpi(extension, '.json');
if isJson
    payload.format = 'KROGER JSON 1';
    payload.description = description;
    payload.rxns = rxns;
    kroger_json_write(file, payload, defects_db_matrix_fields());
    return
end
save(file, 'rxns', '-v7');
end
