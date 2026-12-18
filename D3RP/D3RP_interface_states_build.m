function interface = D3RP_interface_states_build(conditions, model, mesh, bcL, bcR, elementNames)
% Electronic states on the faces and on layer interfaces (sheet
% densities): the states of a run, or [] when conditions.interface_defects
% is absent or empty.
%
% Python: pykroger.d3rp.interface_states (build_interface).
%
% Inputs: conditions.interface_defects, a struct array or cell array of
% entries.  Each entry:
%   name                        label of the states (text)
%   location                    'left' (the left contact), 'right' (the back
%                               face) or k, the boundary between layer k and
%                               layer k+1 (conditions.layers)
%   kind                        'amphoteric' (charge states +, 0, -; levels
%                               E(+/0) and E(0/-) = E(+/0) + U), 'donor' (+, 0)
%                               or 'acceptor' (0, -)
%   sheet_density_cm2           total density of the states (cm^-2), or
%   density_per_eV_cm2          density per eV over the width (cm^-2 eV^-1)
%   neutral_level_below_Ec_eV   amphoteric: the Fermi level at which the
%                               states are neutral overall (eV below Ec);
%                               default at the left contact its barrier, so
%                               that at equilibrium they are neutral and pin
%                               E_F at the barrier in use (at the back face,
%                               its barrier)
%   center_below_Ec_eV          donor or acceptor: centre of the levels (eV below Ec)
%   U_eV                        amphoteric: E(0/-) - E(+/0) (eV, default 0)
%   width_eV                    width of the uniform distribution of the
%                               levels (eV; 0 = one level); default for
%                               amphoteric states the widest range around the
%                               neutral level with both levels inside the gap,
%                               for donor or acceptor states 0
%   bins                        number of equal energy bins (default 30; 1
%                               for width 0)
%   capture_carriers            names of the carriers the states exchange with
%                               (e.g. {'e^{-}', 'h^{+}', 'STH_{1}^{+1}'})
%   capture_cross_section_cm2   per capture carrier: cross section (cm^2) of
%                               a band carrier, times its thermal velocity
%                               (carrier_mstar_th); NaN for a localized carrier
%   capture_coefficient_cm3_s   per capture carrier: capture coefficient
%                               (cm^3/s) of a localized carrier; NaN for a
%                               band carrier (optional when all capture
%                               carriers are band carriers)
%   metal_exchange_rate_s       at a face ('left' or 'right'): rate (s^-1)
%                               of electron exchange between the states and
%                               the metal of that contact (default 0)
%   interfacial_layer_nm,       left contact only: an interfacial layer
%   interfacial_layer_eps_r     between the metal and the semiconductor
%                               (thickness, nm, and relative permittivity;
%                               default none)
%
% Each bin is one state at its centre energy with the bin's share of the
% density; the same cross sections apply to every transition.  The unknowns
% are the sheet densities n of every charge state of every bin, stored as
% z = ln(n + c0) after the node unknowns and before vR.  For the transition
% (q/q-1) at depth d below Ec of a bin at node j, with A the density in
% charge state q and B in q-1:
%   electron-like carrier (charge -1):  R = c (n A - n1 B)
%   hole-like carrier (charge +1):      R = c (p B - p1 A)
%   the metal (left or right contact):  R_m = nu (A s - B (1 - s)),
%                                       s = 1/(1 + exp((E_t - E_F,metal)/kBT))
% (the metal at the right contact has its Fermi level moved by the applied
% bias, E_F,metal = E_ref + kBT vR)
% with c1 the carrier density whose Fermi level is at the level E_t = Ec - d
% (non-degenerate value times exp(-delta)), and degeneracy factors of the
% states of 1 (D3RP_interface_states_terms.m).  The charge of the states is a
% sheet charge in the Poisson row of their node.  At the left contact the
% potential stays fixed unless an interfacial layer is set: the first Poisson
% row then holds Gauss's law across the layer, (eps_i kBT/delta)(phi_1 -
% phi_metal), phi_1 is solved and the barrier moves with the trapped charge
% (Bardeen).  phi_metal is set at the start of the first run
% (D3RP_interface_states_metal_potential.m) and carried by later runs.
%
% interface: names, entries (struct array: name, kind, node, charges,
% depths_eV, bin_density_cm2, unknowns), n_unknowns, u_node, u_charge,
% u_entry, u_bin, u_density, t_upper, t_lower, t_node, t_depth, t_metal,
% t_right, t_entry, m_transition, m_species, m_coefficient, m_sign, metal_EF_eV, Ec,
% layer ([] or thickness_cm, eps_r, K), phi_metal, phi_start (indices 1-based).
%
% With conditions.interfaces (D3RP_interface_reactions_build.m; bcR and
% elementNames, the element names of the defect database, are then needed)
% the sheet species follow the states' unknowns, in interface.faces.
interface = [];
entries = D3RP_interface_states_entries(conditions);
faceEntries = D3RP_interface_reactions_entries(conditions);
if isempty(entries) && isempty(faceEntries)
    return
end
kT = conditions.kB*conditions.T_anneal;
barrier = model.bands.Ec - bcL.EFs;
barrierRight = barrier;
if nargin >= 5 && ~isempty(bcR)
    barrierRight = model.bands.Ec - bcR.EFs;
end
names = model.names;
vth = model.vth(:);
uNode = [];
uCharge = [];
uEntry = [];
uBin = [];
uDensity = [];
tUpper = [];
tLower = [];
tNode = [];
tDepth = [];
tMetal = [];
tEntry = [];
tRight = [];
mTransition = [];
mSpecies = [];
mCoefficient = [];
mSign = [];
layer = [];
labels = cell(1, numel(entries));
info = struct('name', {}, 'kind', {}, 'node', {}, 'charges', {}, 'depths_eV', {}, 'bin_density_cm2', {}, 'unknowns', {});
for k = 1:numel(entries)
    entry = entries{k};
    labels{k} = local_label(entry, k);
    isLeft = local_is_left(entry);
    isRight = local_is_right(entry);
    if isRight
        [kind, charges, depths, density] = local_levels(entry, model, barrierRight);
    else
        [kind, charges, depths, density] = local_levels(entry, model, barrier);
    end
    node = local_node(entry, conditions, mesh);
    metal = 0;
    if isLeft || isRight
        metal = local_number(entry, 'metal_exchange_rate_s', 0);
    end
    carriers = local_field(entry, 'capture_carriers', {});
    if ischar(carriers)
        carriers = {carriers};
    end
    nCarriers = numel(carriers);
    sigma = local_vector(entry, 'capture_cross_section_cm2', NaN(1, nCarriers));
    coefficientGiven = local_vector(entry, 'capture_coefficient_cm3_s', NaN(1, nCarriers));
    species = zeros(1, nCarriers);
    coefficients = zeros(1, nCarriers);
    for i = 1:nCarriers
        s = find(strcmp(names, carriers{i}), 1);
        species(i) = s;
        if isfinite(sigma(i))
            coefficients(i) = sigma(i)*vth(s);
        else
            coefficients(i) = coefficientGiven(i);
        end
    end
    firstUnknown = numel(uNode) + 1;
    nStates = numel(charges);
    for b = 1:size(depths, 1)
        base = numel(uNode);
        for state = 1:nStates
            uNode(end+1) = node;
            uCharge(end+1) = charges(state);
            uEntry(end+1) = k;
            uBin(end+1) = b;
            uDensity(end+1) = density(b);
        end
        for transition = 1:size(depths, 2)
            tUpper(end+1) = base + transition;
            tLower(end+1) = base + transition + 1;
            tNode(end+1) = node;
            tDepth(end+1) = depths(b, transition);
            tMetal(end+1) = metal;
            tEntry(end+1) = k;
            tRight(end+1) = isRight;
            t = numel(tUpper);
            for i = 1:nCarriers
                if coefficients(i) > 0
                    mTransition(end+1) = t;
                    mSpecies(end+1) = species(i);
                    mCoefficient(end+1) = coefficients(i);
                    if model.q(species(i)) < 0
                        mSign(end+1) = -1;
                    else
                        mSign(end+1) = 1;
                    end
                end
            end
        end
    end
    info(k).name = labels{k};
    info(k).kind = kind;
    info(k).node = node;
    info(k).charges = charges;
    info(k).depths_eV = depths;
    info(k).bin_density_cm2 = density;
    info(k).unknowns = firstUnknown:numel(uNode);
    if isLeft && local_has_layer(entry)
        delta = local_number(entry, 'interfacial_layer_nm', NaN)*1e-7;
        epsLayer = local_number(entry, 'interfacial_layer_eps_r', NaN);
        this = struct();
        this.thickness_cm = delta;
        this.eps_r = epsLayer;
        % C/cm^2 per unit phi
        this.K = epsLayer*conditions.eps0*kT/delta;
        if ~isempty(layer) && (layer.thickness_cm ~= delta || layer.eps_r ~= epsLayer)
            error('interface defects: the left contact entries give different interfacial layers')
        end
        layer = this;
    end
end
% interfaces at the faces (D3RP_interface_reactions_build.m): one unknown per sheet species
metalEF = bcL.EFs - kT*bcL.phi;
faces = [];
if ~isempty(faceEntries)
    if nargin < 6
        error('conditions.interfaces: D3RP_interface_states_build needs bcR and the element names of the defect database')
    end
    faces = D3RP_interface_reactions_build(conditions, model, mesh, bcL, bcR, elementNames, numel(uNode), metalEF);
    firstEntry = numel(info);
    for k = 1:numel(faces.entries)
        face = faces.entries(k);
        first = numel(uNode) + 1;
        for u = face.sheet
            uNode(end+1) = faces.s_node(u);
            uCharge(end+1) = faces.s_charge(u);
            uEntry(end+1) = firstEntry + k;
            uBin(end+1) = 1;
            uDensity(end+1) = faces.site_density(faces.s_site(u));
        end
        labels{end+1} = face.name;
        info(firstEntry + k).name = face.name;
        info(firstEntry + k).kind = 'interface';
        info(firstEntry + k).node = face.node;
        info(firstEntry + k).charges = face.sheet_charges;
        info(firstEntry + k).depths_eV = zeros(0, 0);
        info(firstEntry + k).bin_density_cm2 = zeros(0, 1);
        info(firstEntry + k).unknowns = first:numel(uNode);
    end
    for k = 1:numel(faceEntries)
        entry = faceEntries{k};
        place = local_field(entry, 'location', '');
        isLeftFace = ischar(place) && strcmpi(strtrim(place), 'left');
        if isLeftFace && local_has_layer(entry)
            delta = local_number(entry, 'interfacial_layer_nm', NaN)*1e-7;
            epsLayer = local_number(entry, 'interfacial_layer_eps_r', NaN);
            this = struct();
            this.thickness_cm = delta;
            this.eps_r = epsLayer;
            this.K = epsLayer*conditions.eps0*kT/delta;
            if ~isempty(layer) && (layer.thickness_cm ~= delta || layer.eps_r ~= epsLayer)
                error('interfaces: the left contact entries give different interfacial layers')
            end
            layer = this;
        end
    end
end
interface = struct();
interface.names = labels;
interface.entries = info;
interface.n_unknowns = numel(uNode);
interface.u_node = uNode(:);
interface.u_charge = uCharge(:);
interface.u_entry = uEntry(:);
interface.u_bin = uBin(:);
interface.u_density = uDensity(:);
interface.t_upper = tUpper(:);
interface.t_lower = tLower(:);
interface.t_node = tNode(:);
interface.t_depth = tDepth(:);
interface.t_metal = tMetal(:);
interface.t_right = logical(tRight(:));
interface.t_entry = tEntry(:);
interface.m_transition = mTransition(:);
interface.m_species = mSpecies(:);
interface.m_coefficient = mCoefficient(:);
interface.m_sign = mSign(:);
% metal Fermi level of the left contact (eV, on the bands' scale)
interface.metal_EF_eV = metalEF;
interface.faces = faces;
interface.Ec = model.bands.Ec;
% the bands at every node: with position-dependent bands
% (D3RP_band_profile.m) each state's depth is measured from the conduction
% band at its own node, and its carriers have the levels and densities of
% states of that node
node_Ec = D3RP_node_bands(model);
interface.node_Ec = node_Ec.*ones(1, mesh.J);
interface.node_lnN = D3RP_node_lnN(model, 1:model.Ns).*ones(1, mesh.J);
interface.node_car_E = D3RP_node_carrier_energies(model).*ones(1, mesh.J);
interface.layer = layer;
interface.phi_metal = NaN;
interface.phi_start = bcL.phi;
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

function values = local_vector(entry, name, default)
values = local_field(entry, name, []);
if isempty(values)
    values = default;
end
if iscell(values)
    numbers = NaN(1, numel(values));
    for i = 1:numel(values)
        if ~isempty(values{i})
            numbers(i) = double(values{i});
        end
    end
    values = numbers;
end
values = double(values(:)');
end

function isLeft = local_is_left(entry)
location = local_field(entry, 'location', []);
isLeft = ischar(location) && strcmpi(strtrim(location), 'left');
end

function isRight = local_is_right(entry)
location = local_field(entry, 'location', []);
isRight = ischar(location) && strcmpi(strtrim(location), 'right');
end

function label = local_label(entry, k)
label = local_field(entry, 'name', sprintf('interface defects %d', k));
end

function hasLayer = local_has_layer(entry)
thickness = local_number(entry, 'interfacial_layer_nm', NaN);
hasLayer = isfinite(thickness) && thickness > 0;
end

function [kind, charges, depths, density] = local_levels(entry, model, barrier)
% Kind, charge states (highest first), transition depths below Ec (eV,
% bins x transitions) and the density of each bin (cm^-2).
kind = lower(strtrim(local_field(entry, 'kind', 'amphoteric')));
gap = model.bands.Ec - model.bands.Ev;
switch kind
    case 'amphoteric'
        U = local_number(entry, 'U_eV', 0);
        neutral = local_number(entry, 'neutral_level_below_Ec_eV', barrier);
        % centre of the E(+/0) depths
        center = neutral + U/2;
        defaultWidth = 2*max(min(center - U, gap - center), 0);
        charges = [1, 0, -1];
        % depth of each transition relative to the (+/0) depth
        offsets = [0, -U];
    case {'donor', 'acceptor'}
        center = local_number(entry, 'center_below_Ec_eV', NaN);
        defaultWidth = 0;
        if strcmp(kind, 'donor')
            charges = [1, 0];
        else
            charges = [0, -1];
        end
        offsets = 0;
    otherwise
        error('interface defects: kind must be one of amphoteric, donor, acceptor')
end
width = local_number(entry, 'width_eV', defaultWidth);
if width > 0
    bins = round(local_number(entry, 'bins', 30));
else
    bins = 1;
end
if bins > 1
    first = center - width/2 + width/(2*bins);
    centres = first + width/bins*(0:bins-1)';
else
    centres = center;
end
depths = centres + offsets;
total = local_number(entry, 'sheet_density_cm2', NaN);
if ~isfinite(total)
    total = local_number(entry, 'density_per_eV_cm2', NaN)*width;
end
density = repmat(total/bins, bins, 1);
end

function node = local_node(entry, conditions, mesh)
% Mesh node of an entry: 1 at the left contact, the last node at the back
% face, the node at the boundary between layers k and k+1 otherwise.
if local_is_left(entry)
    node = 1;
    return
end
if local_is_right(entry)
    node = mesh.J;
    return
end
boundary = round(local_number(entry, 'location', NaN));
layers = D3RP_layers(conditions);
xBoundary = layers.interfaces_cm(boundary + 1);
[~, node] = min(abs(mesh.x - mesh.x(1) - xBoundary));
end
