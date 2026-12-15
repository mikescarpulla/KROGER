function [errors, warnings, notes] = D3RP_thermionic_contact_problems(conditions)
% Pre-run checks of the thermionic contact (D3RP_thermionic_contact_setup.m),
% cells of messages: with schottky_thermionic_emission_contact, a hand-given
% band-carrier velocity at a Schottky contact, a localized carrier without an
% explicit one, a missing schottky_ifl_eps_r or thermal mass are errors; a
% Richardson constant more than 10 % from 120.17*m* of the electrons, or the
% switch with no Schottky contact, is a warning.  Without the switch,
% hand-given band velocities at a Schottky contact are a note.
% pyKROGER: pykroger.d3rp.thermionic_contact.thermionic_contact_problems
richardsonMismatchWarning = 0.1;
switchField = 'schottky_thermionic_emission_contact';
errors = {};
warnings = {};
notes = {};
try
    carriers = carrier_list(0, 0, 1, 1, conditions);
catch
    return
end
names = carriers.names;
isBand = logical(carriers.is_band(:));
isElectron = logical(carriers.is_electron(:));
sides = {};
allSides = {'left', 'right'};
for s = 1:2
    if D3RP_is_schottky_contact(conditions, allSides{s})
        sides{end+1} = allSides{s};
    end
end
if isfield(conditions, switchField)
    value = conditions.(switchField);
    isValid = numel(value) == 1 && (islogical(value) || (isnumeric(value) && any(value == [0, 1])));
    if ~isValid
        errors{end+1} = sprintf('conditions.%s must be true or false', switchField);
        return
    end
end
if ~D3RP_thermionic_contact_on(conditions)
    for s = 1:numel(sides)
        side = sides{s};
        field = ['carrier_surface_velocity_', side, '_cm_s'];
        if ~isfield(conditions, field)
            continue
        end
        velocity = double(conditions.(field)(:));
        given = {};
        for k = 1:min(numel(velocity), numel(names))
            entry = velocity(1);
            if numel(velocity) > 1
                entry = velocity(k);
            end
            if isBand(k) && isfinite(entry)
                given{end+1} = names{k};
            end
        end
        if ~isempty(given)
            notes{end+1} = sprintf('the band carrier velocities at the Schottky contact (%s) are given by hand in conditions.%s (%s); %s = true derives them from thermionic emission over the image-force lowered barrier', side, field, strjoin(given, ', '), switchField);
        end
    end
    return
end
if isempty(sides)
    warnings{end+1} = sprintf('conditions.%s is on but neither contact is a Schottky contact (EFs_ref Ec or Ev): it has no effect', switchField);
    return
end
relativePermittivity = [];
if isfield(conditions, 'schottky_ifl_eps_r')
    relativePermittivity = double(conditions.schottky_ifl_eps_r(:));
end
isPermittivityValid = numel(relativePermittivity) == 1 && isfinite(relativePermittivity) && relativePermittivity > 0;
if ~isPermittivityValid
    errors{end+1} = sprintf('%s needs conditions.schottky_ifl_eps_r (the relative permittivity of the image-force lowering), one positive number', switchField);
end
hasRichardson = isfield(conditions, 'schottky_richardson_A_cm2K2');
if hasRichardson
    richardson = double(conditions.schottky_richardson_A_cm2K2(:));
    isRichardsonValid = numel(richardson) == 1 && isfinite(richardson) && richardson > 0;
    if ~isRichardsonValid
        errors{end+1} = 'conditions.schottky_richardson_A_cm2K2 (the Richardson constant of the electrons) must be one positive number';
        hasRichardson = false;
    end
end
hasHoleRichardson = isfield(conditions, 'schottky_richardson_hole_A_cm2K2');
if hasHoleRichardson
    holeRichardson = double(conditions.schottky_richardson_hole_A_cm2K2(:));
    isHoleRichardsonValid = numel(holeRichardson) == 1 && isfinite(holeRichardson) && holeRichardson > 0;
    if ~isHoleRichardsonValid
        errors{end+1} = 'conditions.schottky_richardson_hole_A_cm2K2 (the Richardson constant of the holes) must be one positive number';
        hasHoleRichardson = false;
    end
end
masses = D3RP_thermal_masses(conditions, carriers.K);
for k = 1:carriers.K
    if ~isBand(k)
        continue
    end
    if isElectron(k)
        usesMass = ~hasRichardson;
    else
        usesMass = ~hasHoleRichardson;
    end
    hasMass = isfinite(masses(k)) && masses(k) > 0;
    if usesMass && ~hasMass
        errors{end+1} = sprintf('%s needs the thermal mass carrier_mstar_th of the band carrier %s (one positive number) for its Richardson velocity', switchField, names{k});
    end
    if isElectron(k) && hasRichardson && hasMass
        fromMass = D3RP_free_electron_richardson()*masses(k);
        mismatch = abs(richardson/fromMass - 1);
        if mismatch > richardsonMismatchWarning
            warnings{end+1} = sprintf('the Richardson constant schottky_richardson_A_cm2K2 = %g A/cm2/K2 differs by %.0f %% from 120.17 * carrier_mstar_th = %.3g of %s; the thermionic contact uses the given value', richardson, 100*mismatch, fromMass, names{k});
        end
    end
end
for s = 1:numel(sides)
    side = sides{s};
    field = ['carrier_surface_velocity_', side, '_cm_s'];
    velocity = NaN(carriers.K, 1);
    if isfield(conditions, field)
        given = double(conditions.(field)(:));
        if numel(given) == 1
            velocity(:) = given;
        elseif numel(given) == carriers.K
            velocity = given;
        else
            continue
        end
    end
    for k = 1:carriers.K
        if isBand(k) && ~isnan(velocity(k))
            errors{end+1} = sprintf('conditions.%s gives the band carrier %s a velocity at the Schottky contact (%s), where %s derives it from thermionic emission: set that entry to NaN', field, names{k}, side, switchField);
        end
        if ~isBand(k) && isnan(velocity(k))
            errors{end+1} = sprintf('conditions.%s must give the localized carrier %s an explicit velocity at the Schottky contact (%s) (0 if it cannot cross the contact)', field, names{k}, side);
        end
    end
end
end
