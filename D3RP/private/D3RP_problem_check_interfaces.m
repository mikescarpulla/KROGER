function report = D3RP_problem_check_interfaces(conditions, defects, solver, report)
% Pre-run checks of conditions.interfaces (the faces' sheet species and
% interface reactions, D3RP_interface_reactions_build.m), called by
% D3RP_problem_check.m.  Errors: a solver other than D3RP1D_TD, surface
% growth, a free surface Fermi level, a location other than 'left', 'right'
% or a layer boundary k, an unknown reservoir or a reservoir between two
% layers, blocked_species at a face or not a species of the run or moving by
% mediated diffusion, a dipole sheet species between two layers, a place
% tag for the wrong kind of interface (@face at a face, @front and @back
% between two layers), an interfacial layer away from the left
% contact or with bad values, repeated or bad sites, repeated sheet species
% names, a sheet species with no site of its interface or an unknown
% element, an unknown place tag or
% species, metal carriers without a metal reservoir or away from the left
% contact, an element of the metal without metal_mu_eV, a velocity rate with
% other than one bulk reactant, an SRH rate with no band carrier reactant,
% k0 not positive, and a reaction whose charge, elements or interface sites
% do not balance.  An irreversible reaction and a field that is not a field
% are warnings.
% pyKROGER: pykroger.d3rp.problem_check (_check_interfaces, same messages).
entries = D3RP_interface_reactions_entries(conditions);
if isempty(entries)
    return
end
entryFields = {'name', 'location', 'reservoir', 'sites', 'sheet_species', 'reactions', 'metal_mu_eV', 'interfacial_layer_nm', 'interfacial_layer_eps_r', 'from_interface', 'blocked_species'};
sheetFields = {'name', 'charge', 'site', 'elements', 'standard_energy_eV', 'initial_cm2', 'dipole_separation_nm', 'dipole_charge_e', 'dipole_eps_r'};
reactionFields = {'name', 'reactant_names', 'product_names', 'reactant_stoichiometry', 'product_stoichiometry', 'rate_type', 'k0', 'E_activation', 'kb_mode'};
reservoirs = {'metal', 'ambient', 'none'};
places = {'face', 'front', 'back', 'sheet', 'metal', 'ambient'};
rateTypes = {'velocity', 'arrhenius', 'SRH'};
kbModes = {'DetailedBalance', 'irreversible'};
electronNames = {'e^{-}', 'e-'};
holeNames = {'h^{+}', 'h+'};
if ~strcmp(solver, 'D3RP1D_TD')
    report.errors{end+1} = 'conditions.interfaces needs D3RP1D_TD (a problem file or a run with a bias)';
end
if isfield(conditions, 'surface_growth_flag') && strcmp(conditions.surface_growth_flag, 'On')
    report.errors{end+1} = 'conditions.interfaces cannot be used with surface growth (surface_growth_flag On)';
end
if strcmp(D3RP_problem_check_reference(conditions, 'left'), 'equilibrium')
    report.errors{end+1} = 'conditions.interfaces cannot be used with a free surface Fermi level (EFs_ref ''equilibrium'')';
end
carriers = D3RP_problem_check_carrier_names(conditions);
carrierQ = [-1, 1, NaN(1, max(numel(carriers) - 2, 0))];
if isfield(conditions, 'carrier_q') && ~isempty(conditions.carrier_q)
    carrierQ = double(conditions.carrier_q(:)');
end
hasDefects = ~isempty(defects);
elementNames = {};
speciesNames = {};
speciesQ = [];
speciesElements = zeros(0, 0);
if hasDefects
    elementNames = reshape(cellstr(defects.element_names), 1, []);
    nEl = numel(elementNames);
    for k = 1:numel(carriers)
        speciesNames{end+1} = carriers{k};
        if k <= numel(carrierQ)
            speciesQ(end+1) = carrierQ(k);
        else
            speciesQ(end+1) = NaN;
        end
        speciesElements(end+1, 1:nEl) = zeros(1, nEl);
    end
    selection = {};
    if isfield(conditions, 'kinetic_defect_list') && ~isempty(conditions.kinetic_defect_list)
        selection = cellstr(conditions.kinetic_defect_list);
    end
    defectNames = cellstr(defects.defect_names);
    csNames = cellstr(defects.cs_names);
    for d = 1:numel(defectNames)
        if ~isempty(selection) && ~any(strcmp(selection, defectNames{d}))
            continue
        end
        for k = defects.cs_indices_lo(d):defects.cs_indices_hi(d)
            speciesNames{end+1} = csNames{k};
            speciesQ(end+1) = defects.cs_q(k);
            speciesElements(end+1, 1:nEl) = defects.cs_dm(k, 1:nEl);
        end
    end
end
numLayers = 0;
if isfield(conditions, 'layers')
    numLayers = numel(conditions.layers);
end
mediated = {};
if hasDefects && isfield(conditions, 'mediated_diffusion_flag') && strcmp(conditions.mediated_diffusion_flag, 'On') && isfield(defects, 'cs_diffusion_mediator_name')
    mediatorNames = cellstr(defects.cs_diffusion_mediator_name);
    csAll = cellstr(defects.cs_names);
    for k = 1:min(numel(mediatorNames), numel(csAll))
        if ~isempty(strtrim(mediatorNames{k}))
            mediated{end+1} = csAll{k};
        end
    end
end
allSheet = {};
for e = 1:numel(entries)
    entry = entries{e};
    label = sprintf('interfaces(%d)', e);
    report = local_field_warnings(report, entry, entryFields, sprintf('%s.%%s is not a field of an interfaces entry (ignored); the fields are %s', label, strjoin(entryFields, ', ')));
    location = lower(strtrim(local_text(entry, 'location', '')));
    between = false;
    locationKnown = true;
    if ~any(strcmp(location, {'left', 'right'}))
        boundary = local_number(entry, 'location');
        if isfinite(boundary) && boundary == round(boundary) && boundary >= 1 && boundary <= numLayers - 1
            between = true;
            location = sprintf('%d', round(boundary));
        else
            locationKnown = false;
            if numLayers >= 2
                where = sprintf('1 to %d for these layers', numLayers - 1);
            else
                where = 'these conditions have one layer, so no boundary';
            end
            report.errors{end+1} = sprintf('%s: location must be ''left'' (the left contact), ''right'' (the back face) or a layer boundary k (between layers k and k+1; %s)', label, where);
        end
    end
    reservoir = lower(strtrim(local_text(entry, 'reservoir', 'none')));
    if ~any(strcmp(reservoir, reservoirs))
        report.errors{end+1} = sprintf('%s: reservoir must be one of %s', label, strjoin(reservoirs, ', '));
    elseif between && ~strcmp(reservoir, 'none')
        report.errors{end+1} = sprintf('%s: an interface between two layers has no reservoir (none)', label);
    end
    blocked = local_names(local_value(entry, 'blocked_species'));
    if ~isempty(blocked) && ~between && locationKnown
        report.errors{end+1} = sprintf('%s: blocked_species is for an interface between two layers', label);
    end
    for m = 1:numel(blocked)
        if hasDefects && ~any(strcmp(speciesNames, blocked{m}))
            report.errors{end+1} = sprintf('%s: blocked_species %s is not a species of the run', label, blocked{m});
        end
        if any(strcmp(mediated, blocked{m}))
            report.errors{end+1} = sprintf('%s: blocked_species %s moves by mediated diffusion, which cannot be blocked at a boundary', label, blocked{m});
        end
    end
    layerNm = local_number(entry, 'interfacial_layer_nm');
    if isfinite(layerNm)
        if ~strcmp(location, 'left')
            report.errors{end+1} = sprintf('%s: an interfacial layer is built at the left contact only', label);
        end
        if ~(layerNm > 0) || ~(local_number(entry, 'interfacial_layer_eps_r') > 0)
            report.errors{end+1} = sprintf('%s: an interfacial layer needs a positive interfacial_layer_nm and interfacial_layer_eps_r', label);
        end
    end
    sites = local_list(local_value(entry, 'sites'));
    siteNames = {};
    for k = 1:numel(sites)
        name = local_text(sites{k}, 'name', '');
        if any(strcmp(siteNames, name))
            report.errors{end+1} = sprintf('%s: the site %s is given twice', label, name);
        end
        siteNames{end+1} = name;
        if ~(local_number(sites{k}, 'density_cm2') > 0)
            report.errors{end+1} = sprintf('%s: the site %s needs a positive density_cm2', label, name);
        end
    end
    sheet = local_list(local_value(entry, 'sheet_species'));
    sheetNames = {};
    sheetQ = [];
    sheetElements = zeros(0, numel(elementNames));
    sheetSite = {};
    for k = 1:numel(sheet)
        species = sheet{k};
        name = local_text(species, 'name', '');
        report = local_field_warnings(report, species, sheetFields, sprintf('%s sheet species %s: %%s is not a field (ignored); the fields are %s', label, name, strjoin(sheetFields, ', ')));
        if any(strcmp(sheetNames, name)) || any(strcmp(allSheet, name)) || any(strcmp(speciesNames, name))
            report.errors{end+1} = sprintf('%s: the sheet species name %s is used twice', label, name);
        end
        allSheet{end+1} = name;
        site = local_text(species, 'site', '');
        if ~any(strcmp(siteNames, site))
            report.errors{end+1} = sprintf('%s: sheet species %s needs one of the sites of the interface (%s)', label, name, strjoin(siteNames, ', '));
        end
        charge = local_number(species, 'charge');
        if ~isfinite(charge)
            charge = 0;
        end
        counts = zeros(1, numel(elementNames));
        mapping = local_value(species, 'elements');
        if isstruct(mapping)
            given = fieldnames(mapping);
            for f = 1:numel(given)
                if hasDefects
                    index = find(strcmp(elementNames, given{f}));
                    if isempty(index)
                        report.errors{end+1} = sprintf('%s sheet species %s: unknown element %s', label, name, given{f});
                    else
                        counts(index) = double(mapping.(given{f}));
                    end
                end
            end
        end
        dNm = local_number(species, 'dipole_separation_nm');
        if between && isfinite(dNm) && dNm ~= 0
            report.errors{end+1} = sprintf('%s sheet species %s is a dipole; a dipole between two layers is given in the interface file (dipoles), which steps the electron affinity', label, name);
        end
        if isfinite(dNm) && dNm ~= 0
            epsR = local_number(species, 'dipole_eps_r');
            if isfinite(epsR) && ~(epsR > 0)
                report.errors{end+1} = sprintf('%s sheet species %s: dipole_eps_r must be positive', label, name);
            end
        end
        sheetNames{end+1} = name;
        sheetQ(end+1) = charge;
        sheetElements(end+1, :) = counts;
        sheetSite{end+1} = site;
    end
    metalMu = local_value(entry, 'metal_mu_eV');
    reactions = local_list(local_value(entry, 'reactions'));
    for r = 1:numel(reactions)
        reaction = reactions{r};
        rname = local_text(reaction, 'name', sprintf('%d', r));
        rlabel = sprintf('%s reaction %s', label, rname);
        report = local_field_warnings(report, reaction, reactionFields, sprintf('%s: %%s is not a field (ignored); the fields are %s', rlabel, strjoin(reactionFields, ', ')));
        rateType = local_text(reaction, 'rate_type', 'arrhenius');
        if ~any(strcmp(rateType, rateTypes))
            report.errors{end+1} = sprintf('%s: rate_type must be one of %s', rlabel, strjoin(rateTypes, ', '));
        end
        kbMode = local_text(reaction, 'kb_mode', 'DetailedBalance');
        if ~any(strcmp(kbMode, kbModes))
            report.errors{end+1} = sprintf('%s: kb_mode must be DetailedBalance or irreversible', rlabel);
        elseif strcmp(kbMode, 'irreversible')
            report.warnings{end+1} = sprintf('%s is irreversible (a pure sink): it has no reverse rate, so the interface cannot reach equilibrium with the bulk', rlabel);
        end
        if ~(local_number(reaction, 'k0') > 0)
            report.errors{end+1} = sprintf('%s: k0 must be positive', rlabel);
        end
        balanceOk = hasDefects;
        netElements = zeros(1, numel(elementNames));
        netCharge = 0;
        netSites = zeros(1, numel(siteNames));
        bulkReactants = 0;
        bandReactants = 0;
        sideFields = {'reactant_names', 'product_names'};
        stoichFields = {'reactant_stoichiometry', 'product_stoichiometry'};
        signs = [-1, 1];
        for side = 1:2
            names = local_names(local_value(reaction, sideFields{side}));
            nu = local_value(reaction, stoichFields{side});
            if isempty(nu)
                nu = ones(1, numel(names));
            end
            nu = double(nu(:)');
            if numel(nu) ~= numel(names)
                report.errors{end+1} = sprintf('%s: %s needs one number per name', rlabel, stoichFields{side});
                balanceOk = false;
                continue
            end
            sgn = signs(side);
            for t = 1:numel(names)
                text = strtrim(names{t});
                count = nu(t);
                at = strfind(text, '@');
                if isempty(at)
                    report.errors{end+1} = sprintf('%s: the name %s has no place tag (@face, @front, @back, @sheet, @metal, @ambient)', rlabel, text);
                    balanceOk = false;
                    continue
                end
                name = text(1:at(end) - 1);
                place = lower(strtrim(text(at(end) + 1:end)));
                if ~any(strcmp(place, places))
                    report.errors{end+1} = sprintf('%s: unknown place tag @%s', rlabel, place);
                    balanceOk = false;
                    continue
                end
                if any(strcmp(place, {'face', 'front', 'back'}))
                    if ~locationKnown
                        % the location error says it already
                    elseif between && strcmp(place, 'face')
                        report.errors{end+1} = sprintf('%s: %s@face is for a face; between two layers name %s@front (the front layer) or %s@back (the back layer)', rlabel, name, name, name);
                    elseif ~between && ~strcmp(place, 'face')
                        report.errors{end+1} = sprintf('%s: %s@%s is for an interface between two layers; at a face name %s@face', rlabel, name, place, name);
                    end
                    if sgn < 0
                        bulkReactants = bulkReactants + count;
                        if any(strcmp(carriers, name))
                            bandReactants = bandReactants + 1;
                        end
                    end
                    if hasDefects
                        index = find(strcmp(speciesNames, name), 1);
                        if isempty(index)
                            report.errors{end+1} = sprintf('%s: %s is not a species of the run', rlabel, name);
                            balanceOk = false;
                            continue
                        end
                        netCharge = netCharge + sgn*count*speciesQ(index);
                        netElements = netElements + sgn*count*speciesElements(index, :);
                    end
                elseif strcmp(place, 'sheet')
                    index = find(strcmp(sheetNames, name), 1);
                    siteIndex = find(strcmp(siteNames, name), 1);
                    if ~isempty(index)
                        netCharge = netCharge + sgn*count*sheetQ(index);
                        netElements = netElements + sgn*count*sheetElements(index, :);
                        occupied = find(strcmp(siteNames, sheetSite{index}), 1);
                        if ~isempty(occupied)
                            netSites(occupied) = netSites(occupied) + sgn*count;
                        end
                    elseif ~isempty(siteIndex)
                        netSites(siteIndex) = netSites(siteIndex) + sgn*count;
                    else
                        report.errors{end+1} = sprintf('%s: %s@sheet is neither a sheet species nor a site of this interface', rlabel, name);
                        balanceOk = false;
                    end
                elseif strcmp(place, 'metal') && (any(strcmp(electronNames, name)) || any(strcmp(holeNames, name)))
                    if ~strcmp(reservoir, 'metal')
                        report.errors{end+1} = sprintf('%s: %s needs reservoir metal', rlabel, text);
                    end
                    if ~strcmp(location, 'left')
                        report.errors{end+1} = sprintf('%s: carriers at the metal are built at the left contact only', rlabel);
                    end
                    if any(strcmp(holeNames, name))
                        netCharge = netCharge + sgn*count;
                    else
                        netCharge = netCharge - sgn*count;
                    end
                else
                    if ~hasDefects
                        continue
                    end
                    index = find(strcmp(elementNames, name), 1);
                    if isempty(index)
                        report.errors{end+1} = sprintf('%s: %s@%s is not an element (or a carrier at the metal)', rlabel, name, place);
                        balanceOk = false;
                        continue
                    end
                    if ~strcmp(place, reservoir)
                        report.errors{end+1} = sprintf('%s: %s but the reservoir of the interface is %s', rlabel, text, reservoir);
                    end
                    if strcmp(place, 'metal') && ~(isstruct(metalMu) && isfield(metalMu, name)) && strcmp(kbMode, 'DetailedBalance')
                        report.errors{end+1} = sprintf('%s: %s@metal needs metal_mu_eV.%s', rlabel, name, name);
                    end
                    netElements(index) = netElements(index) + sgn*count;
                end
            end
        end
        if strcmp(rateType, 'velocity') && bulkReactants ~= 1
            report.errors{end+1} = sprintf('%s: rate_type velocity needs exactly one bulk reactant (@face)', rlabel);
        end
        if strcmp(rateType, 'SRH') && bandReactants ~= 1
            report.errors{end+1} = sprintf('%s: rate_type SRH needs one band carrier reactant (@face)', rlabel);
        end
        if ~balanceOk
            continue
        end
        if abs(netCharge) > 1e-9
            report.errors{end+1} = sprintf('%s: the charge does not balance (products minus reactants %+g e, counting carriers at the face and the metal)', rlabel, netCharge);
        end
        for k = find(abs(netElements) > 1e-9)
            report.errors{end+1} = sprintf('%s: the element %s does not balance (products minus reactants %+g atoms, counting the reservoirs)', rlabel, elementNames{k}, netElements(k));
        end
        for k = find(abs(netSites) > 1e-9)
            report.errors{end+1} = sprintf('%s: the interface site %s does not balance (products minus reactants %+g; name its empty sites as %s@sheet)', rlabel, siteNames{k}, netSites(k), siteNames{k});
        end
    end
end
end

function report = local_field_warnings(report, entry, allowed, pattern)
if ~isstruct(entry)
    return
end
given = fieldnames(entry);
for f = 1:numel(given)
    if ~any(strcmp(allowed, given{f}))
        report.warnings{end+1} = sprintf(pattern, given{f});
    end
end
end

function value = local_value(entry, name)
value = [];
if isstruct(entry) && isfield(entry, name)
    value = entry.(name);
end
end

function text = local_text(entry, name, default)
text = default;
value = local_value(entry, name);
if ischar(value) && ~isempty(value)
    text = value;
end
end

function value = local_number(entry, name)
value = NaN;
raw = local_value(entry, name);
if isnumeric(raw) && ~isempty(raw)
    value = double(raw(1));
end
end

function list = local_list(source)
% a struct array or a cell array of structs as a cell array
if isempty(source)
    list = {};
elseif iscell(source)
    list = source(:)';
else
    list = cell(1, numel(source));
    for k = 1:numel(source)
        list{k} = source(k);
    end
end
end

function names = local_names(source)
if isempty(source)
    names = {};
elseif ischar(source)
    names = {source};
else
    names = cellstr(source);
    names = names(~cellfun(@(text) isempty(strtrim(text)), names));
    names = reshape(names, 1, []);
end
end
