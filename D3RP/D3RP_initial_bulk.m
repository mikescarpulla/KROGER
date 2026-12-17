function [cbulk, E_ref, c_T_init, layer_bulk] = D3RP_initial_bulk(model, conditions, defects, rxns, T, init_mode)
% Bulk (0D) state of the material at temperature T, for the model built at
% the same T:
%   'equilibrium' : full equilibrium at T with the ambient conditions.ambient_init
%   'fullquench'  : full equilibrium at conditions.T_init and ambient_init,
%                   defect family totals frozen, chargestates and carriers
%                   re-equilibrated at T (KROGER full quench)
%   'user'        : family totals from conditions.init_user_cbulk (Ns x 1),
%                   chargestates and carriers equilibrated at T
% Elements listed in conditions.fixed_element_names have fixed totals
% conditions.fixed_element_concs.  The element chemical potentials of the
% initial equilibrium come from conditions.ambient_mu_function (see
% D3RP_surface_bc) at ambient_init, or directly from conditions.init_mu if
% present.
% Layered wafer (conditions.layers, D3RP_layers.m; 'equilibrium' or
% 'fullquench'): the bulk state of every layer, with its fixed element totals
% (a total of 0 leaves the element out) and its fixed doping N_D - N_A in the
% charge balance.  The layer at the back face is the reference: cbulk and
% E_ref are its state.
% Returns the concentrations cbulk (Ns x 1), the Fermi level E_ref (eV),
% for 'fullquench' the equilibrium concentrations at T_init (else []), and
% layer_bulk (layered wafer, else []): c (Ns x n) and EF (1 x n) of every
% layer.
fixed_el = zeros(1, 0);
fixed_tot = zeros(1, 0);
for k = 1:numel(conditions.fixed_element_names)
    kk = find(strcmp(defects.element_names, conditions.fixed_element_names{k}));
    fixed_el(end+1) = kk(1);
    fixed_tot(end+1) = conditions.fixed_element_concs(k);
end
layer_bulk = [];
layers = D3RP_layers(conditions);
hasLayers = ~isempty(layers);
if ~hasLayers
    [cbulk, E_ref, c_T_init] = local_bulk_state(model, conditions, defects, rxns, T, init_mode, fixed_el, fixed_tot, 0);
    return
end
isUser = strcmp(init_mode, 'user');
if isUser
    error('D3RP_initial_bulk: a layered wafer (conditions.layers) needs init_mode equilibrium or fullquench (or conditions.init_user_C for a user profile)')
end
n = layers.count;
layer_bulk.c = zeros(model.Ns, n);
layer_bulk.EF = zeros(1, n);
for k = 1:n
    % the layer's own bands, with position-dependent bands (D3RP_layer_band_model.m)
    layer_model = D3RP_layer_band_model(model, conditions, k);
    [c, EF, cInit] = local_bulk_state(layer_model, conditions, defects, rxns, T, init_mode, fixed_el, layers.fixed_element_concs(:, k)', layers.net_doping(k));
    layer_bulk.c(:, k) = c;
    layer_bulk.EF(k) = EF;
    isReference = k == layers.reference;
    if isReference
        cbulk = c;
        E_ref = EF;
        c_T_init = cInit;
    end
end
end


function [cbulk, E_ref, c_T_init] = local_bulk_state(model, conditions, defects, rxns, T, init_mode, fixed_el, fixed_tot, fixed_charge)
% bulk state with the fixed element totals fixed_tot (a total of 0 leaves
% the element out) and the fixed doping fixed_charge (cm^-3)
isAbsent = fixed_tot == 0;
absent_el = fixed_el(isAbsent);
fixed_el = fixed_el(~isAbsent);
fixed_tot = fixed_tot(~isAbsent);
isEq = strcmp(init_mode, 'equilibrium');
isFQ = strcmp(init_mode, 'fullquench');
isUser = strcmp(init_mode, 'user');
c_T_init = [];
nfam = numel(model.fam_names);
if isEq
    mu = local_mu_vector(defects, conditions, T, fixed_el);
    mu(absent_el) = -Inf;
    eq = kinetic_equilibrium(model, conditions, T, mu, fixed_el, fixed_tot, fixed_charge);
    cbulk = eq.c;
    E_ref = eq.EF;
elseif isFQ
    modelI = kinetic_network(defects, conditions, conditions.T_init, rxns);
    mu = local_mu_vector(defects, conditions, conditions.T_init, fixed_el);
    mu(absent_el) = -Inf;
    eqI = kinetic_equilibrium(modelI, conditions, conditions.T_init, mu, fixed_el, fixed_tot, fixed_charge);
    Cfam = zeros(nfam, 1);
    for f = 1:nfam
        Cfam(f) = sum(eqI.c(model.fam_members{f}));
    end
    fq = kinetic_fullquench(model, conditions, T, Cfam, fixed_charge);
    cbulk = fq.c;
    E_ref = fq.EF;
    c_T_init = eqI.c;
elseif isUser
    Cfam = zeros(nfam, 1);
    for f = 1:nfam
        Cfam(f) = sum(conditions.init_user_cbulk(model.fam_members{f}));
    end
    fq = kinetic_fullquench(model, conditions, T, Cfam, fixed_charge);
    cbulk = fq.c;
    E_ref = fq.EF;
else
    error('init_mode must be equilibrium, fullquench, or user')
end
end


function mu = local_mu_vector(defects, conditions, T, fixed_el)
% conditions.init_mu (1 x num_elements, eV; -Inf = absent) sets the initial
% chemical potentials directly; otherwise they come from the ambient
% function at ambient_init (elements it does not set are absent)
hasMu = isfield(conditions, 'init_mu');
if hasMu
    mu = conditions.init_mu;
    mu(fixed_el) = NaN;
    return
end
mu = feval(conditions.ambient_mu_function, T, conditions.ambient_init, conditions, defects);
mu = reshape(mu, 1, defects.num_elements);
mu(isnan(mu)) = -Inf;
mu(fixed_el) = NaN;
end
