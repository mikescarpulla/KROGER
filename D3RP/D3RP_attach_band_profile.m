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
unsupported = {};
if isfield(model, 'precips_index')
    unsupported{end + 1} = 'precipitates';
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
if isfield(conditions, 'trap_field_enhancement_reactions') && ~isempty(conditions.trap_field_enhancement_reactions)
    unsupported{end + 1} = 'field-enhanced emission (trap_field_enhancement_reactions)';
end
if isfield(conditions, 'trap_poole_frenkel_reactions') && ~isempty(conditions.trap_poole_frenkel_reactions)
    unsupported{end + 1} = 'Poole-Frenkel lowering (trap_poole_frenkel_reactions)';
end
if ~isempty(unsupported)
    error('position-dependent bands (conditions.layers band fields) do not work yet with %s', strjoin(unsupported, ', '))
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
if D3RP_thermionic_contact_on(conditions)
    unsupported{end + 1} = 'thermionic contacts (schottky_thermionic_emission_contact)';
end
if ~isempty(unsupported)
    error('insulator layers (conditions.layers insulator_flag) do not work yet with %s', strjoin(unsupported, ', '))
end
end
