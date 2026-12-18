function model = D3RP_attach_band_profile(model, conditions, mesh)
% Stores the band profile of the mesh in model.band_profile ([] without
% layer bands, D3RP_band_profile.m) and the insulator layers in
% model.insulator ([] without them, D3RP_insulator_nodes.m), and refuses the
% features that do not follow them yet.
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (attach_band_profile).
profile = D3RP_band_profile(model, conditions, mesh);
model.band_profile = profile;
model.insulator = D3RP_insulator_nodes(conditions, mesh.x);
if ~isempty(model.insulator)
    local_refuse_with_insulator(model, conditions)
end
if isempty(profile)
    return
end
what = 'position-dependent bands (conditions.layers band fields) do';
if isempty(D3RP_layer_band_inputs(conditions))
    what = 'the image potential (image_potential_flag) does';
end
if isfield(model, 'layer_species') && ~isempty(model.layer_species)
    what = 'layer databases (conditions.layers defect_database, reaction_database) do';
end
unsupported = {};
if isfield(model, 'precips_index')
    unsupported{end + 1} = 'precipitates';
end
% interface states follow the bands of their node (D3RP_interface_states_build.m);
% interface reactions (and the image potential) do not yet, but sheet
% species without reactions (such as fixed dipoles) need no bands
bands_only = ~isempty(D3RP_layer_band_inputs(conditions)) && ~D3RP_image_potential_on(conditions) && ~(isfield(model, 'layer_species') && ~isempty(model.layer_species));
if isfield(conditions, 'interface_defects') && ~isempty(conditions.interface_defects) && ~bands_only
    unsupported{end + 1} = 'interface states (interface_defects)';
end
if isfield(conditions, 'interfaces') && ~isempty(conditions.interfaces)
    face_entries = conditions.interfaces;
    if isstruct(face_entries)
        face_entries = num2cell(face_entries);
    end
    with_reactions = false;
    for k = 1:numel(face_entries)
        entry = face_entries{k};
        if isstruct(entry) && isfield(entry, 'reactions') && ~isempty(entry.reactions)
            with_reactions = true;
        end
    end
    if with_reactions || ~bands_only
        unsupported{end + 1} = 'interface reactions (interfaces)';
    end
end
if isfield(conditions, 'surface_growth_flag') && strcmp(conditions.surface_growth_flag, 'On')
    unsupported{end + 1} = 'surface growth';
end
if ~isempty(unsupported)
    error('%s not work yet with %s', what, strjoin(unsupported, ', '))
end
end


function local_refuse_with_insulator(model, conditions)
% Refuses the features that do not work with insulator layers yet.
unsupported = {};
if isfield(model, 'precips_index')
    unsupported{end + 1} = 'precipitates';
end
if isfield(conditions, 'schottky_tunneling_feedback') && logical(conditions.schottky_tunneling_feedback)
    unsupported{end + 1} = 'Schottky tunneling (schottky_tunneling_feedback)';
end
if isfield(conditions, 'schottky_trap_tunneling_reactions') && ~isempty(conditions.schottky_trap_tunneling_reactions)
    unsupported{end + 1} = 'trap-assisted tunneling (schottky_trap_tunneling_reactions)';
end
if isfield(conditions, 'interface_defects') && ~isempty(conditions.interface_defects)
    unsupported{end + 1} = 'interface states (interface_defects)';
end
if isfield(conditions, 'interfaces') && ~isempty(conditions.interfaces)
    unsupported{end + 1} = 'interface reactions (interfaces)';
end
if isfield(conditions, 'surface_growth_flag') && strcmp(conditions.surface_growth_flag, 'On')
    unsupported{end + 1} = 'surface growth';
end
if D3RP_image_potential_on(conditions)
    unsupported{end + 1} = 'the image potential (image_potential_flag)';
end
if D3RP_thermionic_contact_on(conditions)
    unsupported{end + 1} = 'thermionic contacts (schottky_thermionic_emission_contact)';
end
if ~isempty(unsupported)
    error('insulator layers (conditions.layers insulator_flag) do not work yet with %s', strjoin(unsupported, ', '))
end
end
