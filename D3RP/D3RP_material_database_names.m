function pairs = D3RP_material_database_names(layers, materials)
% The databases the materials of the layers name (material.defect_database,
% material.reaction_database): one pair {defect database, reaction
% database} of names per layer (1 x n cell of 1 x 2 cells), '' where the
% material names none or the layer names its own
% (D3RP_layer_database_names.m reads the layer's own name first).  The two
% materials of a graded layer must name the same database, or the layer
% names its own.  materials: as in D3RP_material_table.m.
% Python twin: pyKROGER/src/pykroger/d3rp/material_files.py (material_database_names).
[table_names, table_items] = D3RP_material_table(materials);
if isstruct(layers)
    layers = num2cell(layers);
end
n = numel(layers);
pairs = cell(1, n);
fields = {'defect_database', 'reaction_database'};
for k = 1:n
    layer = layers{k};
    names = D3RP_layer_material_names(layer, k);
    names = names(ismember(names, table_names));
    pair = {'', ''};
    for f = 1:2
        field = fields{f};
        hasOwn = isfield(layer, field) && ~isempty(layer.(field));
        if hasOwn || isempty(names)
            continue
        end
        given = cell(1, numel(names));
        for m = 1:numel(names)
            item = table_items{find(strcmp(table_names, names{m}), 1)};
            given{m} = '';
            if isfield(item, field) && ~isempty(item.(field))
                given{m} = char(item.(field));
            end
        end
        if numel(unique(given)) > 1
            error('conditions.layers(%d): the materials %s name different %s files; name the %s of the graded layer on the layer itself', k, strjoin(names, ' and '), field, field)
        end
        pair{f} = given{1};
    end
    pairs{k} = pair;
end
end
