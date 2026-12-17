function layers = D3RP_layers(conditions)
% Layers of a layered wafer, from the front face (x = 0) to the back face
% (x = L): conditions.layers is a struct array (one entry per layer) with
%   name                  label (text)
%   thickness_um          thickness (um)
%   donor_density_cm3     ionized donors N_D (cm^-3): fixed positive charge
%   acceptor_density_cm3  ionized acceptors N_A (cm^-3): fixed negative charge
%   fixed_element_concs   (optional) totals of conditions.fixed_element_names
%                         in this layer (cm^-3, one per element; default
%                         conditions.fixed_element_concs).  A total of 0
%                         leaves the element out of the layer.
%   electron_affinity_eV, band_gap_eV, Nc_cm3, Nv_cm3, eps_r  (optional) the
%                         layer's own bands and permittivity, a number or a
%                         [front, back] pair for a graded layer
%                         (D3RP_band_profile.m).  A layer that gives none of
%                         them has the material's own.
% The doping is a fixed, fully ionized background charge (no dopant species,
% no freeze-out); it enters Poisson's equation and the charge balance of
% each layer's bulk state (D3RP_initial_bulk.m).  The wafer thickness is the
% sum of the layer thicknesses.  Every layer has the same defects and
% reactions; the doping, the defect totals and (with the optional band
% fields) the bands and permittivity differ.
% Returns [] if conditions has no layers, else a struct with
%   count, names, thickness_cm (1 x n), interfaces_cm (1 x n+1, 0 .. L),
%   net_doping (1 x n, N_D - N_A, cm^-3), fixed_element_concs (nfixed x n),
%   reference (the layer at the back face, whose bulk Fermi level is E_ref).
layers = [];
hasLayers = isfield(conditions, 'layers') && ~isempty(conditions.layers);
if ~hasLayers
    return
end
source = conditions.layers;
if iscell(source)
    source = [source{:}];
end
n = numel(source);
nfixed = numel(conditions.fixed_element_names);
layers.count = n;
layers.names = cell(1, n);
layers.thickness_cm = zeros(1, n);
layers.net_doping = zeros(1, n);
layers.fixed_element_concs = zeros(nfixed, n);
for k = 1:n
    layer = source(k);
    layers.names{k} = sprintf('layer %d', k);
    if isfield(layer, 'name') && ~isempty(layer.name)
        layers.names{k} = layer.name;
    end
    if layer.thickness_um <= 0
        error('conditions.layers(%d).thickness_um must be positive', k)
    end
    layers.thickness_cm(k) = layer.thickness_um*1e-4;
    donors = 0;
    if isfield(layer, 'donor_density_cm3') && ~isempty(layer.donor_density_cm3)
        donors = layer.donor_density_cm3;
    end
    acceptors = 0;
    if isfield(layer, 'acceptor_density_cm3') && ~isempty(layer.acceptor_density_cm3)
        acceptors = layer.acceptor_density_cm3;
    end
    layers.net_doping(k) = donors - acceptors;
    totals = conditions.fixed_element_concs(:);
    hasTotals = isfield(layer, 'fixed_element_concs') && ~isempty(layer.fixed_element_concs);
    if hasTotals
        totals = layer.fixed_element_concs(:);
    end
    if numel(totals) ~= nfixed
        error('conditions.layers(%d).fixed_element_concs needs one total per element of conditions.fixed_element_names (%d)', k, nfixed)
    end
    layers.fixed_element_concs(:, k) = totals;
end
layers.interfaces_cm = [0, cumsum(layers.thickness_cm)];
layers.reference = n;
hasThickness = isfield(conditions, 'thickness_um') && ~isempty(conditions.thickness_um);
if hasThickness
    mismatch = abs(conditions.thickness_um*1e-4 - layers.interfaces_cm(end)) > 1e-9*layers.interfaces_cm(end);
    if mismatch
        error('conditions.thickness_um (%g um) differs from the sum of the layer thicknesses (%g um); leave thickness_um out with layers', conditions.thickness_um, 1e4*layers.interfaces_cm(end))
    end
end
end
