function faces = D3RP_interface_reactions_build(conditions, model, mesh, bcL, bcR, elementNames, firstUnknown, metalEF)
% Interfaces: sheet species, interface reactions and dipoles at the faces,
% and sheet species, reactions and crossing rules between two layers
% (conditions.interfaces); [] when absent or empty.
%
% Python: pykroger.d3rp.interface_reactions (build_faces).
%
% Design "D3RP: interfaces, interface reactions and a reusable barrier
% package", sections 2 to 6, at the faces (the left contact and the right
% face) and at the boundaries between layers (conditions.layers).  A boundary
% uses the mesh node on it (which belongs to the front layer) and the next
% node (the first of the back layer), so no second node is added.
%
% conditions.interfaces is a struct array or cell array of entries:
%   name                      label (text)
%   location                  'left' (the left contact, x = 0), 'right' (the
%                             back face) or k, the boundary between layer k
%                             and layer k+1 (conditions.layers, counted
%                             from 1)
%   reservoir                 'metal', 'ambient' or 'none' (default 'none';
%                             'none' between layers)
%   sites                     interface sites: entries with name, density_cm2
%   sheet_species             species that exist only on the interface
%                             (cm^-2), entries with:
%     name                    label, unique among all species
%     charge                  charge (e)
%     site                    name of the interface site it occupies
%     elements                atoms it holds relative to the perfect crystal
%                             and the clean interface (struct element ->
%                             count, default none)
%     standard_energy_eV      g at E_F = 0 and element chemical potentials 0,
%                             the reference of cs_Eform (default 0)
%     initial_cm2             density at the start (default 0)
%     dipole_separation_nm,   a dipole sheet species: charge separation d
%     dipole_charge_e,        (nm), the charge q of its two ends (e, default
%     dipole_eps_r            1) and the relative permittivity across it
%                             (default conditions.eps_r), at either face.
%                             The potential steps across the face by
%                             sum q e n d/(eps0 eps_r), higher on the side
%                             of the positive ends; d > 0 puts the positive
%                             ends toward +x (into the semiconductor at the
%                             left contact, toward the metal or ambient at
%                             the right face).  So d > 0 lowers the electron
%                             barrier at the left contact and raises it at
%                             the right face.  Not between layers: a fixed
%                             dipole there is given in the interface file
%                             and steps the electron affinity
%                             (D3RP_interface_conditions.m)
%   reactions                 interface reactions in the rxns format with a
%                             place tag on each name:
%     name                    label
%     reactant_names,         X@face (species X of the bulk at the face node;
%     product_names           at a face only), X@front and X@back (species X
%                             of the bulk at the last node of the front
%                             layer, on the boundary, or at the first node of
%                             the back layer; between layers only),
%                             X@sheet (a sheet species, or an interface site
%                             name for an empty site), e^{-}@metal,
%                             h^{+}@metal (carriers at the metal Fermi level;
%                             left contact only), El@metal and El@ambient
%                             (element El at the metal's or the ambient's
%                             chemical potential)
%     reactant_stoichiometry, numbers of each name (default 1 each)
%     product_stoichiometry
%     rate_type               'velocity': kf = k0 (cm/s) times the empty or
%                             occupied fraction of every sheet reactant (one
%                             bulk reactant); 'arrhenius': kf =
%                             k0 exp(-Ea/kBT), units set by the reaction
%                             order; 'SRH': kf = k0 (cross section, cm^2)
%                             times the thermal velocity of its band carrier
%                             reactant, exp(-Ea/kBT)
%     k0, E_activation        (E_activation eV, default 0)
%     kb_mode                 'DetailedBalance' (default) or 'irreversible'
%   metal_mu_eV               element chemical potentials of the metal
%                             (struct element -> mu, eV, cs_Eform reference)
%   interfacial_layer_nm,     left contact only: an interfacial layer (as for
%   interfacial_layer_eps_r   conditions.interface_defects)
%   blocked_species           between layers only: bulk species that do not
%                             drift or diffuse across the boundary (the mesh
%                             face from the boundary node to the next node);
%                             they cross only by the reactions of the
%                             interface, e.g. X@front -> X@back (default
%                             none)
%
% Rates per area: R = kf prod(a_reactants^nu) - kb prod(a_products^nu), with
% the activity a of a bulk species its density at the face node (cm^-3), of
% a sheet species its sheet density, of an empty site the site density minus
% the densities of its occupants, and 1 for a reservoir.  With kb_mode
% 'DetailedBalance' kb = kf exp(dG0/kBT) from the electrochemical potentials
% eta = eta0 + kBT ln a:
%   bulk species   eta0 = g - kBT ln N + kBT delta + q kBT phi, with g and
%                  ln N of the node's layer and band position
%                  (conditions.layers, layer databases)
%   sheet species  eta0 = g - kBT ln N_site + q kBT phi
%   empty site     eta0 = -kBT ln N_site
%   e^{-}@metal    eta0 = E_F,metal; h^{+}@metal: -E_F,metal
%   El@metal       eta0 = metal_mu_eV.(El); El@ambient: the ambient's mu at
%                  that face (bc.mu)
% so every reaction is at rest in equilibrium (lattice-gas statistics on each
% site), also a reaction X@front -> X@back that moves a species across a
% band offset or between two layer databases.  The sheet densities are unknowns z = ln(n + c0) after those of
% conditions.interface_defects, before vR (D3RP_interface_states_build.m).
%
% firstUnknown: number of interface unknowns before the sheet species.
% Term kinds: 0 bulk species at the face, 1 sheet species, 2 empty site,
% 3 carrier at the metal, 4 element at a reservoir.  Indices are 1-based;
% every term has its node (t_node), and blocked_species and blocked_faces
% list the species blocked at the boundaries and the mesh face of each.
faces = [];
entries = D3RP_interface_reactions_entries(conditions);
if isempty(entries)
    return
end
kT = conditions.kB*conditions.T_anneal;
nElements = numel(elementNames);
names = model.names;
layerInfo = D3RP_layers(conditions);
layerCount = 1;
if ~isempty(layerInfo)
    layerCount = layerInfo.count;
end
speciesAbsent = [];
if isfield(model, 'band_profile') && ~isempty(model.band_profile) && isfield(model.band_profile, 'species_absent')
    speciesAbsent = model.band_profile.species_absent;
end
mediated = [];
if isfield(model, 'med') && isfield(model.med, 'n') && model.med.n > 0
    mediated = model.med.sp(:)';
end
faces = struct();
faces.names = {};
info = struct('name', {}, 'location', {}, 'node', {}, 'node_back', {}, 'reservoir', {}, 'blocked_species', {}, ...
    'sheet_names', {}, 'site_names', {}, 'sheet', {}, 'sites', {}, 'sheet_elements', {}, 'sheet_charges', {});
sName = {};
sCharge = [];
sNode = [];
sG = [];
sLnN = [];
sSite = [];
sInitial = [];
sEntry = [];
sDipole = [];
sLeft = [];
siteDensity = [];
siteEntry = [];
rEntry = [];
rNode = [];
rLnkf = [];
rIrreversible = [];
rNames = {};
tReaction = [];
tKind = [];
tIndex = [];
tNu = [];
tSide = [];
tEta0 = [];
tCharge = [];
tNode = [];
blockedSpecies = [];
blockedFaces = [];
for k = 1:numel(entries)
    entry = entries{k};
    label = local_field(entry, 'name', sprintf('interface %d', k));
    location = local_location(local_field(entry, 'location', ''), layerCount);
    between = isnumeric(location);
    if between
        [node, nodeBack] = local_boundary_nodes(layerInfo, mesh, location);
        bc = bcR;
    elseif strcmp(location, 'left')
        node = 1;
        nodeBack = node;
        bc = bcL;
    else
        node = mesh.J;
        nodeBack = node;
        bc = bcR;
    end
    reservoir = lower(strtrim(local_field(entry, 'reservoir', 'none')));
    if ~any(strcmp(reservoir, {'metal', 'ambient', 'none'}))
        error('conditions.interfaces %s: reservoir must be metal, ambient or none', label)
    end
    if between && ~strcmp(reservoir, 'none')
        error('conditions.interfaces %s: an interface between two layers has no reservoir (none)', label)
    end
    blocked = local_names(local_field(entry, 'blocked_species', {}));
    if ~isempty(blocked) && ~between
        error('conditions.interfaces %s: blocked_species is for an interface between two layers', label)
    end
    for m = 1:numel(blocked)
        s = find(strcmp(names, blocked{m}), 1);
        if isempty(s)
            error('conditions.interfaces %s: blocked_species %s is not a species', label, blocked{m})
        end
        if any(mediated == s)
            error('conditions.interfaces %s: blocked_species %s moves by mediated diffusion, which cannot be blocked at a boundary', label, blocked{m})
        end
        if ~any(blockedSpecies == s & blockedFaces == node)
            blockedSpecies(end+1) = s;
            blockedFaces(end+1) = node;
        end
    end
    sites = local_list(local_field(entry, 'sites', {}));
    siteNames = cell(1, numel(sites));
    firstSite = numel(siteDensity);
    for m = 1:numel(sites)
        siteNames{m} = sites{m}.name;
        siteDensity(end+1) = double(sites{m}.density_cm2);
        siteEntry(end+1) = k;
    end
    species = local_list(local_field(entry, 'sheet_species', {}));
    sheetNames = cell(1, numel(species));
    firstSheet = numel(sName);
    sheetElements = zeros(numel(species), nElements);
    for m = 1:numel(species)
        sp = species{m};
        sheetNames{m} = sp.name;
        site = local_field(sp, 'site', '');
        siteIndex = find(strcmp(siteNames, site), 1);
        if isempty(siteIndex)
            error('conditions.interfaces %s: sheet species %s needs one of the sites of the interface', label, sp.name)
        end
        sName{end+1} = sp.name;
        sCharge(end+1) = local_number(sp, 'charge', 0);
        sNode(end+1) = node;
        sLeft(end+1) = ischar(location) && strcmp(location, 'left');
        sG(end+1) = local_number(sp, 'standard_energy_eV', 0);
        sSite(end+1) = firstSite + siteIndex;
        sLnN(end+1) = log(siteDensity(firstSite + siteIndex));
        sInitial(end+1) = local_number(sp, 'initial_cm2', 0);
        sEntry(end+1) = k;
        dNm = local_number(sp, 'dipole_separation_nm', 0);
        if between && dNm ~= 0
            error('conditions.interfaces %s: sheet species %s is a dipole; a dipole between two layers is given in the interface file (dipoles), which steps the electron affinity', label, sp.name)
        end
        epsDipole = local_number(sp, 'dipole_eps_r', conditions.eps_r);
        chargeDipole = local_number(sp, 'dipole_charge_e', 1);
        % step of psi/kBT per unit sheet density: q e d/(eps0 eps_r kBT)
        sDipole(end+1) = chargeDipole*conditions.q*dNm*1e-7/(conditions.eps0*epsDipole*kT);
        sheetElements(m, :) = local_elements(local_field(sp, 'elements', []), elementNames, sp.name);
    end
    switch reservoir
        case 'metal'
            muReservoir = local_element_mu(local_field(entry, 'metal_mu_eV', []), elementNames);
        case 'ambient'
            if isfield(bc, 'mu')
                muReservoir = bc.mu(:)';
            else
                muReservoir = NaN(1, nElements);
            end
        otherwise
            muReservoir = NaN(1, nElements);
    end
    reactions = local_list(local_field(entry, 'reactions', {}));
    for r = 1:numel(reactions)
        reaction = reactions{r};
        rname = local_field(reaction, 'name', sprintf('%s reaction %d', label, numel(rEntry) + 1));
        rateType = local_field(reaction, 'rate_type', 'arrhenius');
        if ~any(strcmp(rateType, {'velocity', 'arrhenius', 'SRH'}))
            error('interface reaction %s: rate_type must be one of velocity, arrhenius, SRH', rname)
        end
        kbMode = local_field(reaction, 'kb_mode', 'DetailedBalance');
        if ~any(strcmp(kbMode, {'DetailedBalance', 'irreversible'}))
            error('interface reaction %s: kb_mode must be DetailedBalance or irreversible', rname)
        end
        k0 = local_number(reaction, 'k0', NaN);
        Ea = local_number(reaction, 'E_activation', 0);
        if ~(k0 > 0)
            error('interface reaction %s: k0 must be positive', rname)
        end
        lnkf = log(k0) - Ea/kT;
        rIndex = numel(rEntry) + 1;
        terms = struct('kind', {}, 'index', {}, 'nu', {}, 'side', {}, 'eta0', {}, 'charge', {}, 'node', {});
        sides = {'reactant', 'product'};
        sideSign = [-1, 1];
        for sideIndex = 1:2
            list = local_names(local_field(reaction, [sides{sideIndex}, '_names'], {}));
            nu = local_field(reaction, [sides{sideIndex}, '_stoichiometry'], []);
            if isempty(nu)
                nu = ones(1, numel(list));
            end
            nu = double(nu(:)');
            if numel(nu) ~= numel(list)
                error('interface reaction %s: %s_stoichiometry needs one number per name', rname, sides{sideIndex})
            end
            for t = 1:numel(list)
                [name, place] = local_split(list{t});
                term = struct('kind', 0, 'index', 0, 'nu', nu(t), 'side', sideSign(sideIndex), 'eta0', 0, 'charge', 0, 'node', node);
                switch place
                    case {'face', 'front', 'back'}
                        s = find(strcmp(names, name), 1);
                        if isempty(s)
                            error('interface reaction %s: %s is not a species', rname, name)
                        end
                        if between && strcmp(place, 'face')
                            error('interface reaction %s: %s@face is for a face; between two layers name %s@front (the front layer) or %s@back (the back layer)', rname, name, name, name)
                        end
                        if ~between && ~strcmp(place, 'face')
                            error('interface reaction %s: %s@%s is for an interface between two layers; at a face name %s@face', rname, name, place, name)
                        end
                        if strcmp(place, 'back')
                            term.node = nodeBack;
                        end
                        if ~isempty(speciesAbsent) && speciesAbsent(s, term.node)
                            if ~between
                                sideLabel = 'there';
                            elseif strcmp(place, 'back')
                                sideLabel = 'the back layer';
                            else
                                sideLabel = 'the front layer';
                            end
                            error('interface reaction %s: %s is not in the database of %s (conditions.layers defect_database)', rname, name, sideLabel)
                        end
                        term.kind = 0;
                        term.index = s;
                        term.eta0 = model.g(s) - kT*model.lnN(s);
                        term.charge = model.q(s);
                    case 'sheet'
                        m = find(strcmp(sheetNames, name), 1);
                        if ~isempty(m)
                            term.kind = 1;
                            term.index = firstSheet + m;
                            term.eta0 = sG(term.index) - kT*sLnN(term.index);
                            term.charge = sCharge(term.index);
                        else
                            m = find(strcmp(siteNames, name), 1);
                            if isempty(m)
                                error('interface reaction %s: %s@sheet is neither a sheet species nor an interface site of this interface', rname, name)
                            end
                            term.kind = 2;
                            term.index = firstSite + m;
                            term.eta0 = -kT*log(siteDensity(term.index));
                        end
                    otherwise
                        isElectron = any(strcmp(name, {'e^{-}', 'e-'}));
                        isHole = any(strcmp(name, {'h^{+}', 'h+'}));
                        if strcmp(place, 'metal') && (isElectron || isHole)
                            if between || ~strcmp(location, 'left')
                                error('interface reaction %s: carriers at the metal are built at the left contact only', rname)
                            end
                            term.kind = 3;
                            if isHole
                                term.index = 2;
                                term.eta0 = -metalEF;
                            else
                                term.index = 1;
                                term.eta0 = metalEF;
                            end
                        else
                            e = find(strcmp(elementNames, name), 1);
                            if isempty(e)
                                error('interface reaction %s: %s@%s is not an element (or a carrier at the metal)', rname, name, place)
                            end
                            if ~strcmp(place, reservoir)
                                error('interface reaction %s: %s@%s but the reservoir of %s is %s', rname, name, place, label, reservoir)
                            end
                            mu = muReservoir(e);
                            if ~isfinite(mu) && strcmp(kbMode, 'DetailedBalance')
                                error('interface reaction %s: element %s has no chemical potential at the %s', rname, name, place)
                            end
                            if ~isfinite(mu)
                                mu = 0;
                            end
                            term.kind = 4;
                            term.index = e;
                            term.eta0 = mu;
                        end
                end
                terms(end+1) = term;
            end
        end
        reactantTerms = terms([terms.side] < 0);
        switch rateType
            case 'velocity'
                bulk = reactantTerms([reactantTerms.kind] == 0);
                if numel(bulk) ~= 1 || bulk(1).nu ~= 1
                    error('interface reaction %s: rate_type velocity needs exactly one bulk reactant', rname)
                end
                for t = 1:numel(reactantTerms)
                    if reactantTerms(t).kind == 1
                        lnkf = lnkf - reactantTerms(t).nu*sLnN(reactantTerms(t).index);
                    elseif reactantTerms(t).kind == 2
                        lnkf = lnkf - reactantTerms(t).nu*log(siteDensity(reactantTerms(t).index));
                    end
                end
            case 'SRH'
                band = [];
                for t = 1:numel(reactantTerms)
                    s = reactantTerms(t).index;
                    if reactantTerms(t).kind == 0 && model.carrier(s) > 0 && isfinite(model.vth(s))
                        band(end+1) = s;
                    end
                end
                if numel(band) ~= 1
                    error('interface reaction %s: rate_type SRH needs one band carrier reactant @face', rname)
                end
                lnkf = lnkf + log(model.vth(band));
        end
        rEntry(end+1) = k;
        rNode(end+1) = node;
        rLnkf(end+1) = lnkf;
        rIrreversible(end+1) = strcmp(kbMode, 'irreversible');
        rNames{end+1} = rname;
        for t = 1:numel(terms)
            tReaction(end+1) = rIndex;
            tKind(end+1) = terms(t).kind;
            tIndex(end+1) = terms(t).index;
            tNu(end+1) = terms(t).nu;
            tSide(end+1) = terms(t).side;
            tEta0(end+1) = terms(t).eta0;
            tNode(end+1) = terms(t).node;
            % the electrostatic part q kBT phi of bulk and sheet species
            if terms(t).kind <= 1
                tCharge(end+1) = terms(t).charge;
            else
                tCharge(end+1) = 0;
            end
        end
    end
    faces.names{end+1} = label;
    info(k).name = label;
    info(k).location = location;
    info(k).node = node;
    info(k).node_back = nodeBack;
    info(k).reservoir = reservoir;
    info(k).blocked_species = blocked;
    info(k).sheet_names = sheetNames;
    info(k).site_names = siteNames;
    info(k).sheet = firstSheet + (1:numel(species));
    info(k).sites = firstSite + (1:numel(sites));
    info(k).sheet_elements = sheetElements;
    info(k).sheet_charges = sCharge(firstSheet + (1:numel(species)));
end
faces.entries = info;
faces.n_sheet = numel(sName);
faces.first_unknown = firstUnknown;
faces.sheet_names = sName;
faces.s_charge = sCharge(:);
faces.s_node = sNode(:);
faces.s_site = sSite(:);
faces.s_initial = sInitial(:);
faces.s_entry = sEntry(:);
faces.s_dipole = sDipole(:);
faces.site_density = siteDensity(:);
faces.site_entry = siteEntry(:);
faces.r_entry = rEntry(:);
faces.r_node = rNode(:);
faces.r_lnkf = rLnkf(:);
faces.r_irreversible = logical(rIrreversible(:));
faces.r_names = rNames;
faces.t_reaction = tReaction(:);
faces.t_kind = tKind(:);
faces.t_index = tIndex(:);
faces.t_nu = tNu(:);
faces.t_side = tSide(:);
faces.t_eta0 = tEta0(:);
faces.t_charge = tCharge(:);
faces.t_node = tNode(:);
% species that cross a boundary between layers only by its reactions: no
% drift or diffusion across the mesh face from the boundary node onward
faces.blocked_species = blockedSpecies(:);
faces.blocked_faces = blockedFaces(:);
% the dipoles of each face: the step of psi/kBT across the left contact
% (semiconductor minus metal) and across the right face (outside minus
% semiconductor) per unit sheet density
faces.s_left = logical(sLeft(:));
faces.s_dipole_left = faces.s_dipole;
faces.s_dipole_left(~faces.s_left) = 0;
faces.s_dipole_right = faces.s_dipole;
faces.s_dipole_right(faces.s_left) = 0;
faces.has_dipole = any(faces.s_dipole_left ~= 0);
faces.has_dipole_right = any(faces.s_dipole_right ~= 0);
faces.has_metal_carriers = any(faces.t_kind == 3);
end

function location = local_location(value, layerCount)
% 'left', 'right', or the boundary k (a number, between layers k and k+1)
if ischar(value)
    location = lower(strtrim(value));
    if any(strcmp(location, {'left', 'right'}))
        return
    end
    value = str2double(location);
end
if isnumeric(value) && numel(value) == 1 && isfinite(value) && value == round(value) && value >= 1 && value <= layerCount - 1
    location = double(value);
    return
end
if layerCount >= 2
    where = sprintf('1 to %d for these layers', layerCount - 1);
else
    where = 'these conditions have one layer, so no boundary';
end
error('conditions.interfaces: location must be ''left'', ''right'' or a layer boundary k (between layers k and k+1; %s)', where)
end

function [node, nodeBack] = local_boundary_nodes(layerInfo, mesh, boundary)
% The node on the boundary between layers boundary and boundary+1 (the last
% node of the front layer) and the next node (the first of the back layer)
x = mesh.x(:)' - mesh.x(1);
[~, node] = min(abs(x - layerInfo.interfaces_cm(boundary + 1)));
nodeBack = node + 1;
interfaces = layerInfo.interfaces_cm(:)';
tolerance = 1e-9*interfaces(end);
upper = [interfaces(2:end) + tolerance, Inf];
owner = zeros(1, numel(x));
for j = 1:numel(x)
    owner(j) = find(x(j) <= upper, 1);
end
owner = min(owner, layerInfo.count);
if nodeBack > numel(x) || owner(node) ~= boundary || owner(nodeBack) ~= boundary + 1
    error('conditions.interfaces: the mesh has no node on the boundary between layers %d and %d', boundary, boundary + 1)
end
end

function value = local_field(entry, name, default)
value = default;
if isfield(entry, name) && ~isempty(entry.(name))
    value = entry.(name);
end
end

function value = local_number(entry, name, default)
value = local_field(entry, name, []);
if isempty(value)
    value = default;
    return
end
value = double(value(1));
end

function list = local_list(source)
% A struct array or cell array as a cell array of structs
if iscell(source)
    list = source(:)';
    return
end
list = cell(1, numel(source));
for k = 1:numel(source)
    list{k} = source(k);
end
end

function list = local_names(source)
% Names as a cell array of non-empty strings
if ischar(source)
    source = {source};
end
list = {};
for k = 1:numel(source)
    if ~isempty(strtrim(source{k}))
        list{end+1} = strtrim(source{k});
    end
end
end

function [name, place] = local_split(text)
% 'X@place' -> X, place
at = find(text == '@', 1, 'last');
if isempty(at)
    error('interface reaction: the name %s has no place tag (@face, @front, @back, @sheet, @metal, @ambient)', text)
end
name = strtrim(text(1:at-1));
place = lower(strtrim(text(at+1:end)));
if ~any(strcmp(place, {'face', 'sheet', 'metal', 'ambient', 'front', 'back'}))
    error('interface reaction: unknown place tag @%s in %s', place, text)
end
end

function out = local_elements(mapping, elementNames, label)
out = zeros(1, numel(elementNames));
if isempty(mapping) || ~isstruct(mapping)
    return
end
fields = fieldnames(mapping);
for k = 1:numel(fields)
    e = find(strcmp(elementNames, fields{k}), 1);
    if isempty(e)
        error('sheet species %s: unknown element %s', label, fields{k})
    end
    out(e) = double(mapping.(fields{k}));
end
end

function mu = local_element_mu(mapping, elementNames)
mu = NaN(1, numel(elementNames));
if isempty(mapping) || ~isstruct(mapping)
    return
end
fields = fieldnames(mapping);
for k = 1:numel(fields)
    e = find(strcmp(elementNames, fields{k}), 1);
    if ~isempty(e)
        mu(e) = double(mapping.(fields{k}));
    end
end
end
