function values = D3RP_material_bands(material, T, kB)
% Band values of a material at T: electron_affinity_eV, band_gap_eV,
% Nc_cm3, Nv_cm3, eps_r ([] where the material leaves the inputs out).
% The vacuum level is fixed, so the electron affinity follows the conduction
% band edge: chi(T) = chi + Ec(TRef) - Ec(T) (kinetic_band_params.m).
fields = D3RP_material_fields();
for k = 1:numel(fields.layer_band)
    values.(fields.layer_band{k}) = [];
end
flag = 'Off';
if isfield(material, 'T_dep_bands_flag') && ~isempty(material.T_dep_bands_flag)
    flag = material.T_dep_bands_flag;
end
if strcmp(flag, 'On')
    inputs = {'Eg0', 'varshini_a', 'varshini_b', 'EcT_fraction', 'TRef', 'NcRef', 'NvRef'};
else
    inputs = {'EgRef', 'EvRef', 'NcRef', 'NvRef'};
end
hasInputs = true;
for k = 1:numel(inputs)
    if ~isfield(material, inputs{k}) || isempty(material.(inputs{k}))
        hasInputs = false;
    end
end
hasAffinity = isfield(material, 'electron_affinity_eV') && ~isempty(material.electron_affinity_eV);
if hasInputs
    band_inputs = struct();
    for k = 1:numel(inputs)
        band_inputs.(inputs{k}) = material.(inputs{k});
    end
    band_inputs.T_dep_bands_flag = flag;
    band_inputs.kB = kB;
    bands = kinetic_band_params(T, band_inputs);
    bands_ref = bands;
    if strcmp(flag, 'On')
        bands_ref = kinetic_band_params(band_inputs.TRef, band_inputs);
    end
    values.band_gap_eV = bands.Eg;
    values.Nc_cm3 = bands.Nc;
    values.Nv_cm3 = bands.Nv;
    if hasAffinity
        values.electron_affinity_eV = material.electron_affinity_eV + bands_ref.Ec - bands.Ec;
    end
elseif hasAffinity
    values.electron_affinity_eV = material.electron_affinity_eV;
end
if isfield(material, 'eps_r') && ~isempty(material.eps_r)
    values.eps_r = material.eps_r;
end
end
