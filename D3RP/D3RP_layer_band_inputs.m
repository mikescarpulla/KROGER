function inputs = D3RP_layer_band_inputs(conditions)
% Band fields of the layers of a layered wafer (position-dependent bands;
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py).
% Every layer of conditions.layers (D3RP_layers.m) may give its own bands;
% a field it leaves out (absent or empty) keeps the material value:
%   electron_affinity_eV  electron affinity chi (eV); needs the material
%                         affinity conditions.electron_affinity_eV, which it
%                         is compared with
%   band_gap_eV           band gap (eV)
%   Nc_cm3, Nv_cm3        effective densities of states (cm^-3)
%   eps_r                 relative permittivity
% Each is one number (uniform layer) or a pair [front, back]: a graded
% layer, linear in depth from its front face to its back face (Nc and Nv
% linear in their logarithm).  The values are those at conditions.TRef; the
% temperature dependence of the material bands is carried over to every
% layer unchanged.
% Returns [] when no layer gives any of these fields, else a struct with the
% material values (field material) and one n x 2 array of [front, back]
% values per field.
inputs = [];
layer_info = D3RP_layers(conditions);
if isempty(layer_info)
    return
end
names = {'electron_affinity_eV', 'band_gap_eV', 'Nc_cm3', 'Nv_cm3', 'eps_r'};
source = conditions.layers;
if iscell(source)
    source = [source{:}];
end
given = false;
affinity_given = false;
for k = 1:numel(source)
    for m = 1:numel(names)
        if isfield(source(k), names{m}) && ~isempty(source(k).(names{m}))
            given = true;
            if m == 1
                affinity_given = true;
            end
        end
    end
end
if ~given
    return
end
T_ref = 300;
if isfield(conditions, 'TRef') && ~isempty(conditions.TRef)
    T_ref = conditions.TRef;
end
reference = kinetic_band_params(T_ref, conditions);
has_material_affinity = isfield(conditions, 'electron_affinity_eV') && ~isempty(conditions.electron_affinity_eV);
if affinity_given && ~has_material_affinity
    error('conditions.layers: a layer gives electron_affinity_eV; the material affinity conditions.electron_affinity_eV is needed as its reference')
end
material_affinity = 0;
if has_material_affinity
    material_affinity = conditions.electron_affinity_eV;
end
material = struct('electron_affinity_eV', material_affinity, 'band_gap_eV', reference.Eg, 'Nc_cm3', reference.Nc, 'Nv_cm3', reference.Nv, 'eps_r', conditions.eps_r);
inputs.material = material;
for m = 1:numel(names)
    name = names{m};
    values = zeros(layer_info.count, 2);
    for k = 1:layer_info.count
        values(k, :) = material.(name);
        if isfield(source(k), name) && ~isempty(source(k).(name))
            value = source(k).(name);
            value = value(:)';
            if numel(value) == 1
                values(k, :) = [value, value];
            elseif numel(value) == 2
                values(k, :) = value;
            else
                error('conditions.layers(%d).%s must be one number or a [front, back] pair', k, name)
            end
        end
        if m > 1 && any(values(k, :) <= 0)
            error('conditions.layers(%d).%s must be positive', k, name)
        end
    end
    inputs.(name) = values;
end
end
