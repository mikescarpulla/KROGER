function report = D3RP_problem_check_interface_defects(conditions, solver, report)
% Pre-run checks of conditions.interface_defects (defect states on a layer
% boundary or a face, D3RP_interface_states_build.m), called by
% D3RP_problem_check.m.  Errors: a solver other than D3RP1D_TD, surface
% growth, a free surface Fermi level (EFs_ref 'equilibrium'), a location that
% is neither 'left', 'right' nor a layer boundary, an unknown kind, not exactly one of
% sheet_density_cm2 and density_per_eV_cm2, a negative density, per-eV
% density with no width, a missing level, a negative width, a bins value that
% is not a positive whole number, levels outside the gap, capture inputs that
% do not give each capture carrier one non-negative cross section or
% coefficient (a coefficient for a localized carrier), a metal exchange rate
% away from a contact, an interfacial layer away from the left contact, either
% with bad values, an
% interfacial layer with no Schottky barrier, and left contact entries with
% different interfacial layers.  A field that is not an entry field is a
% warning.
% pyKROGER: pykroger.d3rp.problem_check (_check_interface_defects, same messages).
entries = D3RP_interface_states_entries(conditions);
if isempty(entries)
    return
end
fieldNames = {'name', 'location', 'kind', 'sheet_density_cm2', 'density_per_eV_cm2', 'neutral_level_below_Ec_eV', 'center_below_Ec_eV', 'U_eV', 'width_eV', 'bins', 'capture_carriers', 'capture_cross_section_cm2', 'capture_coefficient_cm3_s', 'metal_exchange_rate_s', 'interfacial_layer_nm', 'interfacial_layer_eps_r', 'from_interface'};
kindNames = {'amphoteric', 'donor', 'acceptor'};
if ~strcmp(solver, 'D3RP1D_TD')
    report.errors{end+1} = 'conditions.interface_defects needs D3RP1D_TD (a problem file or a run with a bias)';
end
if isfield(conditions, 'surface_growth_flag') && strcmp(conditions.surface_growth_flag, 'On')
    report.errors{end+1} = 'conditions.interface_defects cannot be used with surface growth (surface_growth_flag On)';
end
leftReference = D3RP_problem_check_reference(conditions, 'left');
if strcmp(leftReference, 'equilibrium')
    report.errors{end+1} = 'conditions.interface_defects cannot be used with a free surface Fermi level (EFs_ref ''equilibrium'')';
end
numLayers = 0;
if isfield(conditions, 'layers')
    numLayers = numel(conditions.layers);
end
barrierValues = D3RP_problem_check_values(conditions, 'EFs_left_eV');
isSchottkyLeft = strcmp(leftReference, 'Ec') && ~isempty(barrierValues);
barrier = NaN;
if isSchottkyLeft
    barrier = barrierValues(1);
end
rightReference = D3RP_problem_check_reference(conditions, 'right');
barrierRightValues = D3RP_problem_check_values(conditions, 'EFs_right_eV');
isSchottkyRight = strcmp(rightReference, 'Ec') && ~isempty(barrierRightValues);
barrierRight = NaN;
if isSchottkyRight
    barrierRight = barrierRightValues(1);
end
gap = NaN;
if D3RP_problem_check_present(conditions, 'T_anneal')
    try
        bands = kinetic_band_params(conditions.T_anneal(1), conditions);
        gap = bands.Eg;
    catch
        gap = NaN;
    end
end
carrierNames = D3RP_problem_check_carrier_names(conditions);
carrierKinds = repmat({'band'}, 1, numel(carrierNames));
if isfield(conditions, 'carrier_kind')
    carrierKinds = cellstr(conditions.carrier_kind);
end
layer = [];
for k = 1:numel(entries)
    entry = entries{k};
    label = sprintf('interface_defects(%d)', k);
    if isstruct(entry)
        given = fieldnames(entry);
        for f = 1:numel(given)
            if ~any(strcmp(given{f}, fieldNames))
                report.warnings{end+1} = sprintf('%s.%s is not a field of an interface defects entry (ignored); the fields are %s', label, given{f}, strjoin(fieldNames, ', '));
            end
        end
    end
    location = local_value(entry, 'location');
    isLeft = ischar(location) && strcmpi(strtrim(location), 'left');
    isRight = ischar(location) && strcmpi(strtrim(location), 'right');
    if ~(isLeft || isRight)
        boundary = local_number(entry, 'location');
        isBoundary = isfinite(boundary) && boundary == round(boundary) && boundary >= 1 && boundary <= numLayers - 1;
        if ~isBoundary
            where = 'these conditions have one layer, so no boundary';
            if numLayers >= 2
                where = sprintf('1 to %d for these layers', numLayers - 1);
            end
            report.errors{end+1} = sprintf('%s.location must be ''left'' (the left contact), ''right'' (the back face) or a layer boundary k (between layers k and k+1; %s)', label, where);
        end
    end
    kind = local_value(entry, 'kind');
    if isempty(kind)
        kind = 'amphoteric';
    end
    kind = lower(strtrim(char(kind)));
    if ~any(strcmp(kind, kindNames))
        report.errors{end+1} = sprintf('%s.kind must be one of %s', label, strjoin(kindNames, ', '));
        continue
    end
    sheet = local_number(entry, 'sheet_density_cm2');
    perEV = local_number(entry, 'density_per_eV_cm2');
    if isfinite(sheet) == isfinite(perEV)
        report.errors{end+1} = sprintf('%s needs exactly one of sheet_density_cm2 (cm^-2) and density_per_eV_cm2 (cm^-2 eV^-1)', label);
    elseif (isfinite(sheet) && sheet < 0) || (isfinite(perEV) && perEV < 0)
        report.errors{end+1} = sprintf('%s: the density must be zero or positive', label);
    end
    U = 0;
    if ~isempty(local_value(entry, 'U_eV'))
        U = local_number(entry, 'U_eV');
    end
    if strcmp(kind, 'amphoteric')
        neutral = local_number(entry, 'neutral_level_below_Ec_eV');
        if ~isfinite(neutral)
            if isLeft && isSchottkyLeft
                neutral = barrier;
            elseif isRight && isSchottkyRight
                neutral = barrierRight;
            else
                report.errors{end+1} = sprintf('%s (amphoteric) needs neutral_level_below_Ec_eV (eV below Ec); only at a Schottky contact does it default to the barrier', label);
                continue
            end
        end
        center = neutral + U/2;
        defaultWidth = 0;
        if isfinite(gap)
            defaultWidth = 2*max(min(center - U, gap - center), 0);
        end
        offsets = [0, -U];
    else
        center = local_number(entry, 'center_below_Ec_eV');
        if ~isfinite(center)
            report.errors{end+1} = sprintf('%s (%s) needs center_below_Ec_eV (eV below Ec)', label, kind);
            continue
        end
        defaultWidth = 0;
        offsets = 0;
    end
    width = defaultWidth;
    if ~isempty(local_value(entry, 'width_eV'))
        width = local_number(entry, 'width_eV');
    end
    if ~(width >= 0)
        report.errors{end+1} = sprintf('%s.width_eV must be zero or positive', label);
        continue
    end
    if isfinite(perEV) && ~(width > 0)
        report.errors{end+1} = sprintf('%s: density_per_eV_cm2 needs a positive width_eV', label);
    end
    bins = 30;
    if ~isempty(local_value(entry, 'bins'))
        bins = local_number(entry, 'bins');
    end
    if ~(bins >= 1 && bins == round(bins))
        report.errors{end+1} = sprintf('%s.bins must be a positive whole number', label);
    end
    shallowest = center - width/2 + min(offsets);
    deepest = center + width/2 + max(offsets);
    if isfinite(gap) && (shallowest < -1e-9 || deepest > gap + 1e-9)
        report.errors{end+1} = sprintf('%s: the levels reach %.3g to %.3g eV below Ec, outside the gap (0 to %.3g eV); narrow width_eV or move the levels', label, shallowest, deepest, gap);
    end
    captureCarriers = local_value(entry, 'capture_carriers');
    if isempty(captureCarriers)
        captureCarriers = {};
    end
    captureCarriers = cellstr(captureCarriers);
    numCapture = numel(captureCarriers);
    sigma = local_vector(entry, 'capture_cross_section_cm2', numCapture);
    coefficient = local_vector(entry, 'capture_coefficient_cm3_s', numCapture);
    if numel(sigma) ~= numCapture || numel(coefficient) ~= numCapture
        report.errors{end+1} = sprintf('%s: capture_cross_section_cm2 and capture_coefficient_cm3_s need one entry per capture carrier (%d; NaN where not used)', label, numCapture);
    else
        for i = 1:numCapture
            carrier = captureCarriers{i};
            index = find(strcmp(carrier, carrierNames), 1);
            if isempty(index)
                report.errors{end+1} = sprintf('%s: capture carrier %s is not a carrier (%s)', label, carrier, strjoin(carrierNames, ', '));
                continue
            end
            isBand = strcmp(carrierKinds{index}, 'band');
            hasSigma = isfinite(sigma(i));
            hasCoefficient = isfinite(coefficient(i));
            isBad = hasSigma + hasCoefficient ~= 1 || (hasSigma && sigma(i) < 0) || (hasCoefficient && coefficient(i) < 0);
            if isBad
                report.errors{end+1} = sprintf('%s: give %s one non-negative capture_cross_section_cm2 or capture_coefficient_cm3_s (NaN for the other)', label, carrier);
            elseif hasSigma && ~isBand
                report.errors{end+1} = sprintf('%s: %s is a localized carrier (no thermal velocity): give its capture_coefficient_cm3_s instead of a cross section', label, carrier);
            end
        end
    end
    if ~isempty(local_value(entry, 'metal_exchange_rate_s'))
        metalRate = local_number(entry, 'metal_exchange_rate_s');
        if ~(isLeft || isRight)
            report.errors{end+1} = sprintf('%s.metal_exchange_rate_s is for states at a contact (''left'' or ''right'') only', label);
        elseif ~(metalRate >= 0)
            report.errors{end+1} = sprintf('%s.metal_exchange_rate_s must be zero or positive (s^-1)', label);
        end
    end
    hasLayer = ~isempty(local_value(entry, 'interfacial_layer_nm')) || ~isempty(local_value(entry, 'interfacial_layer_eps_r'));
    if hasLayer
        thickness = local_number(entry, 'interfacial_layer_nm');
        epsLayer = local_number(entry, 'interfacial_layer_eps_r');
        if ~isLeft
            report.errors{end+1} = sprintf('%s: an interfacial layer is for states at the left contact only', label);
        elseif ~(thickness > 0 && epsLayer > 0)
            report.errors{end+1} = sprintf('%s: the interfacial layer needs a positive interfacial_layer_nm and interfacial_layer_eps_r', label);
        elseif ~isSchottkyLeft
            report.errors{end+1} = sprintf('%s: an interfacial layer needs a Schottky barrier at the left contact (EFs_ref Ec and EFs_left_eV)', label);
        elseif ~isempty(layer) && ~isequal(layer, [thickness, epsLayer])
            report.errors{end+1} = 'conditions.interface_defects: the left contact entries give different interfacial layers';
        else
            layer = [thickness, epsLayer];
        end
    end
end
end


function value = local_value(entry, field)
% A field of an entry, [] when missing or empty.
value = [];
if isstruct(entry) && isfield(entry, field)
    value = entry.(field);
end
end


function number = local_number(entry, field)
% One number from a field of an entry, NaN when missing, empty, text or more
% than one value.
number = NaN;
value = local_value(entry, field);
if (isnumeric(value) || islogical(value)) && numel(value) == 1
    number = double(value);
end
end


function values = local_vector(entry, field, count)
% The numbers of a field of an entry as a row; NaN(1, count) when missing.
value = local_value(entry, field);
if isempty(value)
    values = NaN(1, count);
    return
end
values = NaN(1, 0);
if isnumeric(value) || islogical(value)
    values = double(value(:)');
end
end
