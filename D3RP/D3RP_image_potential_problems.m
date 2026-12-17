function [errors, warnings, notes] = D3RP_image_potential_problems(conditions)
% Pre-run checks of the image potential (D3RP_image_potential_shift.m):
% cell arrays of messages.
% Python twin: pyKROGER/src/pykroger/d3rp/image_potential.py (image_potential_problems).
errors = {};
warnings = {};
notes = {};
if ~isfield(conditions, 'image_potential_flag') || isempty(conditions.image_potential_flag)
    if isfield(conditions, 'image_potential_cutoff_nm') && ~isempty(conditions.image_potential_cutoff_nm)
        notes{end + 1} = 'conditions.image_potential_cutoff_nm is set but image_potential_flag is not On: no image potential';
    end
    return
end
value = conditions.image_potential_flag;
if ~ischar(value) || ~any(strcmp(value, {'On', 'Off'}))
    errors{end + 1} = 'conditions.image_potential_flag must be ''On'' or ''Off''';
    return
end
if strcmp(value, 'Off')
    return
end
try
    cutoff = D3RP_image_potential_cutoff(conditions);
catch
    errors{end + 1} = 'conditions.image_potential_cutoff_nm must be a positive number (nm)';
    return
end
symmetric = isfield(conditions, 'symmetry_flag') && strcmp(conditions.symmetry_flag, 'On');
if isempty(D3RP_image_potential_sides(conditions, symmetric))
    warnings{end + 1} = 'conditions.image_potential_flag is On but no contact is a Schottky contact (EFs_ref Ec or Ev): no image potential';
end
unsupported = {};
if isfield(conditions, 'layers') && ~isempty(conditions.layers)
    layerList = conditions.layers;
    for k = 1:numel(layerList)
        if iscell(layerList)
            layer = layerList{k};
        else
            layer = layerList(k);
        end
        if isfield(layer, 'insulator_flag') && strcmp(layer.insulator_flag, 'On')
            unsupported{end + 1} = sprintf('insulator layers (layer %d)', k);
            break
        end
    end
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
if ~isempty(unsupported)
    errors{end + 1} = ['the image potential (image_potential_flag) does not work yet with ', strjoin(unsupported, ', ')];
end
if cutoff < 0.1
    warnings{end + 1} = sprintf('conditions.image_potential_cutoff_nm = %g nm: wells this deep at the contact node make the exchange with the metal hard to solve accurately (0.1 nm or more)', cutoff);
end
if isfield(conditions, 'eps_r')
    si = D3RP_si_constants();
    eps_r = double(conditions.eps_r);
    depth = si.elementary_charge_C/(16*pi*si.vacuum_permittivity_F_m*eps_r*cutoff*1e-9);
    notes{end + 1} = sprintf('image potential: a charge 1 species has a well %.2f eV deep at the contact node (eps_r %g, cut-off %g nm), a charge Z species Z^2 times that; mobile charged defects may pile up at the metal', depth, eps_r, cutoff);
end
end
