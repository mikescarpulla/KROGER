function [cbulk, E_ref, c_T_init] = D3RP_initial_bulk(model, conditions, defects, rxns, T, init_mode)
% Bulk (0D) state of the material at temperature T, for the model built at
% the same T:
%   'equilibrium' : full equilibrium at T and conditions.pO2_init
%   'fullquench'  : full equilibrium at conditions.T_init and pO2_init,
%                   defect family totals frozen, chargestates and carriers
%                   re-equilibrated at T (KROGER full quench)
%   'user'        : family totals from conditions.init_user_cbulk (Ns x 1),
%                   chargestates and carriers equilibrated at T
% Elements listed in conditions.fixed_element_names have fixed totals
% conditions.fixed_element_concs.  conditions.init_mu, if present, gives the
% element chemical potentials of the initial equilibrium directly.
% Returns the concentrations cbulk (Ns x 1), the Fermi level E_ref (eV) and,
% for 'fullquench', the equilibrium concentrations at T_init (else []).
fixed_el = zeros(1, 0);
fixed_tot = zeros(1, 0);
for k = 1:numel(conditions.fixed_element_names)
    kk = find(strcmp(defects.element_names, conditions.fixed_element_names{k}));
    fixed_el(end+1) = kk(1);
    fixed_tot(end+1) = conditions.fixed_element_concs(k);
end
isEq = strcmp(init_mode, 'equilibrium');
isFQ = strcmp(init_mode, 'fullquench');
isUser = strcmp(init_mode, 'user');
c_T_init = [];
nfam = numel(model.fam_names);
if isEq
    mu = local_mu_vector(defects, conditions, T, conditions.pO2_init, fixed_el);
    eq = kinetic_equilibrium(model, conditions, T, mu, fixed_el, fixed_tot);
    cbulk = eq.c;
    E_ref = eq.EF;
elseif isFQ
    modelI = kinetic_network(defects, conditions, conditions.T_init, rxns);
    mu = local_mu_vector(defects, conditions, conditions.T_init, conditions.pO2_init, fixed_el);
    eqI = kinetic_equilibrium(modelI, conditions, conditions.T_init, mu, fixed_el, fixed_tot);
    Cfam = zeros(nfam, 1);
    for f = 1:nfam
        Cfam(f) = sum(eqI.c(model.fam_members{f}));
    end
    fq = kinetic_fullquench(model, conditions, T, Cfam);
    cbulk = fq.c;
    E_ref = fq.EF;
    c_T_init = eqI.c;
elseif isUser
    Cfam = zeros(nfam, 1);
    for f = 1:nfam
        Cfam(f) = sum(conditions.init_user_cbulk(model.fam_members{f}));
    end
    fq = kinetic_fullquench(model, conditions, T, Cfam);
    cbulk = fq.c;
    E_ref = fq.EF;
else
    error('init_mode must be equilibrium, fullquench, or user')
end
end


function mu = local_mu_vector(defects, conditions, T, pO2, fixed_el)
% conditions.init_mu (1 x num_elements, eV; -Inf = absent) sets the initial
% chemical potentials directly (any material); otherwise Ga2O3 at pO2
hasMu = isfield(conditions, 'init_mu');
if hasMu
    mu = conditions.init_mu;
    mu(fixed_el) = NaN;
    return
end
[mu_Ga, mu_O] = D3RP_chem_potentials(T, pO2, conditions);
mu = -Inf(1, defects.num_elements);
iGa = find(strcmp(defects.element_names, 'Ga'));
iO = find(strcmp(defects.element_names, 'O'));
mu(iGa) = mu_Ga;
mu(iO) = mu_O;
mu(fixed_el) = NaN;
end
