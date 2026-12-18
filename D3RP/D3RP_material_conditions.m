function out = D3RP_material_conditions(conditions, materials)
% The conditions of a run whose layers name materials.
%   run_conditions = D3RP_material_conditions(conditions, materials)
% conditions.layers(k).material is the name of a material (material.name,
% D3RP_material_load.m), or a pair {front, back} of names for a graded
% layer (grading 'linear', the default and for now the only profile: the
% electron affinity, band gap and permittivity linear in depth, Nc and Nv
% linear in their logarithm).  A layer that names a material gives none of
% the band fields of D3RP_layer_band_inputs.m (each value has one place: the
% material); every layer names one, or none does.  materials: a cell array
% of materials (or one material, or a struct with one material per field,
% D3RP_material_table.m), a variable of its own, never stored in the
% conditions.  A script may change the values of a material in memory
% between runs.
% The result is a copy of the conditions in which the reference material
% (the one at the back face of the last layer that is not an insulator,
% D3RP_reference_material_name.m) fills the material fields
% (D3RP_material_fields.m), and every layer of another material gets the
% band fields that give its band offsets against the reference exactly at
% the run temperature T_anneal (vacuum level continuous; D3RP_material_bands.m).
% A wafer whose layers all name the reference material runs exactly as one
% without materials.  out.layer_materials_T_K records the temperature of the
% layer bands; KROGER.D3RP1D_TD refuses layers that name materials without
% it, or with another temperature than T_anneal
% (D3RP_material_check_resolved.m).  Conditions of an earlier call are built
% again for their T_anneal and the current materials.  Without layers that
% name materials the conditions are returned unchanged.
% pyKROGER: pykroger.d3rp.material_files.material_conditions.
out = conditions;
if ~D3RP_layers_name_materials(conditions)
    return
end
fields = D3RP_material_fields();
[table_names, table_items] = D3RP_material_table(materials);
source = out.layers;
if isstruct(source)
    source = num2cell(source);
end
source = reshape(source, 1, []);
isResolved = isfield(out, 'layer_materials_T_K');
if isResolved
    % undo the earlier call: its reference material fields and layer band fields
    for k = 1:numel(fields.material)
        if isfield(out, fields.material{k})
            out = rmfield(out, fields.material{k});
        end
    end
    for k = 1:numel(source)
        present = intersect(fieldnames(source{k}), fields.layer_band);
        source{k} = rmfield(source{k}, present);
    end
    out = rmfield(out, 'layer_materials_T_K');
    if isfield(out, 'layer_material_databases')
        out = rmfield(out, 'layer_material_databases');
    end
    % and what D3RP_interface_conditions.m added after it
    out = D3RP_interface_strip(out);
end
n = numel(source);
layer_names = cell(1, n);
for k = 1:n
    names = D3RP_layer_material_names(source{k}, k);
    if isempty(names)
        error('conditions.layers(%d) names no material: when one layer names a material (layers(k).material), every layer does', k)
    end
    given = {};
    for m = 1:numel(fields.layer_band)
        if isfield(source{k}, fields.layer_band{m}) && ~isempty(source{k}.(fields.layer_band{m}))
            given{end+1} = fields.layer_band{m};
        end
    end
    if ~isempty(given)
        error('conditions.layers(%d) names a material and gives %s: the bands come from the material (change the value in the material in memory)', k, strjoin(given, ', '))
    end
    for m = 1:numel(names)
        if ~any(strcmp(table_names, names{m}))
            available = 'none';
            if ~isempty(table_names)
                available = strjoin(table_names, ', ');
            end
            error('conditions.layers(%d) names the material %s, which is not among the materials given (%s)', k, names{m}, available)
        end
    end
    layer_names{k} = names;
end
given = {};
for m = 1:numel(fields.material)
    if isfield(out, fields.material{m}) && ~isempty(out.(fields.material{m}))
        given{end+1} = fields.material{m};
    end
end
if ~isempty(given)
    error('the layers name materials and the conditions give %s: a material property has one place, the material (change the value in the material in memory)', strjoin(given, ', '))
end
if ~isfield(out, 'T_anneal') || isempty(out.T_anneal)
    error('D3RP_material_conditions: the temperature conditions.T_anneal (K) is missing')
end
T = out.T_anneal(1);
kB = out.kB;
out.layers = source;
reference_name = D3RP_reference_material_name(out);
reference = table_items{strcmp(table_names, reference_name)};
for m = 1:numel(fields.material)
    field = fields.material{m};
    if isfield(reference, field) && ~isempty(reference.(field))
        out.(field) = reference.(field);
    end
end
reference_now = D3RP_material_bands(reference, T, kB);
hasDOS = isfield(reference, 'NcRef') && ~isempty(reference.NcRef) && isfield(reference, 'NvRef') && ~isempty(reference.NvRef);
reference_TRef = [];
if hasDOS
    T_ref = T;
    if isfield(out, 'TRef') && ~isempty(out.TRef)
        T_ref = out.TRef;
    end
    reference_TRef = kinetic_band_params(T_ref, out);
end
for k = 1:n
    layer = source{k};
    for m = 1:numel(fields.layer_band)
        layer.(fields.layer_band{m}) = [];
    end
    names = layer_names{k};
    isReference = numel(names) == 1 && strcmp(names{1}, reference_name);
    if ~isReference
        layer_values = cell(1, numel(names));
        for p = 1:numel(names)
            layer_values{p} = D3RP_material_bands(table_items{strcmp(table_names, names{p})}, T, kB);
        end
        for m = 1:numel(fields.layer_band)
            field = fields.layer_band{m};
            present = false(1, numel(names));
            for p = 1:numel(names)
                present(p) = ~isempty(layer_values{p}.(field));
            end
            if ~any(present)
                continue
            end
            if ~all(present) || isempty(reference_now.(field))
                lacking = reference_name;
                if ~all(present)
                    lacking = names{find(~present, 1)};
                end
                error('conditions.layers(%d): the material %s gives no %s (needed for the band offsets against the reference material %s)', k, lacking, field, reference_name)
            end
            converted = zeros(1, numel(names));
            for p = 1:numel(names)
                value = layer_values{p}.(field);
                % the layer value that gives the offset at T against the
                % reference, in the form D3RP_layer_band_inputs.m compares
                % with the reference values at TRef
                if strcmp(field, 'electron_affinity_eV')
                    converted(p) = out.electron_affinity_eV + value - reference_now.(field);
                elseif strcmp(field, 'band_gap_eV')
                    converted(p) = reference_TRef.Eg + value - reference_now.(field);
                elseif strcmp(field, 'Nc_cm3')
                    converted(p) = reference_TRef.Nc*value/reference_now.(field);
                elseif strcmp(field, 'Nv_cm3')
                    converted(p) = reference_TRef.Nv*value/reference_now.(field);
                else
                    converted(p) = value;
                end
            end
            layer.(field) = converted;
        end
    end
    source{k} = layer;
end
% one struct array: every layer with the same fields
all_fields = {};
for k = 1:n
    names_k = fieldnames(source{k});
    for m = 1:numel(names_k)
        if ~any(strcmp(all_fields, names_k{m}))
            all_fields{end+1} = names_k{m};
        end
    end
end
for k = 1:n
    missing = setdiff(all_fields, fieldnames(source{k}));
    for m = 1:numel(missing)
        source{k}.(missing{m}) = [];
    end
    source{k} = orderfields(source{k}, all_fields);
end
out.layers = [source{:}];
% the databases the materials name, for the layers that name none themselves
% (D3RP_layer_database_names.m)
database_names = D3RP_material_database_names(source, materials);
namesAny = false;
for k = 1:numel(database_names)
    namesAny = namesAny || any(~cellfun(@isempty, database_names{k}));
end
if namesAny
    out.layer_material_databases = database_names;
end
out.layer_materials_T_K = T;
end
