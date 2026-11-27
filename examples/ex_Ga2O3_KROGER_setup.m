function [conditions, defects] = ex_Ga2O3_KROGER_setup(T_list)
% KROGER equilibrium problem for beta-Ga2O3 with the Varley database:
% mu_Ga and mu_O at pO2 = 1 atm (D3RP_Ga2O3_chem_potentials: the
% thermochemistry G functions if they are on the path, else built-in fits),
% impurities at mu = -30 eV (absent unless fixed), Fermi-Dirac carriers
% with STH, quantum vibrational entropy.
if nargin < 1
    T_list = 2100:-200:500;
end
root = ex_paths();
S = load(fullfile(root, 'Ga2O3', 'Ga2O3_Varley_all_defects_new_092724.mat'));
defects = S.defects;
conditions = struct();
conditions = ex_constants(conditions);
conditions.T_equilibrium = T_list;
conditions.num_T_equilibrium = numel(T_list);
conditions.kBT_equilibrium = conditions.kB*T_list;
conditions.T_dep_bands_flag = 'On';
dEg = 1.05248e-3*T_list.^2./(T_list + 676.975);
conditions.EgT_equilibrium = 5 - dEg;
conditions.EcT_equilibrium = 5*ones(size(dEg));
conditions.EvT_equilibrium = dEg;
conditions.NcT_equilibrium = 1e19*(T_list/300).^1.5;
conditions.NvT_equilibrium = 5e20*(T_list/300).^1.5;
conditions.num_elements = defects.num_elements;
conditions.T_dep_matrix_mu_flag = 'On';
conditions.P_units = 'atm';
conditions.P_tot = 1;
conditions.muT_equilibrium = -30*ones(conditions.num_T_equilibrium, defects.num_elements);
iGa = find(strcmp(cellstr(defects.element_names), 'Ga'));
iO = find(strcmp(cellstr(defects.element_names), 'O'));
for k = 1:conditions.num_T_equilibrium
    [conditions.muT_equilibrium(k, iGa), conditions.muT_equilibrium(k, iO)] = D3RP_Ga2O3_chem_potentials(T_list(k), 1, conditions);
end
conditions.Nd = 0;
conditions.Na = 0;
conditions.fixed_defects = zeros(defects.num_defects, 1);
conditions.num_fixed_defects = 0;
conditions.fixed_conc_flag = zeros(1, defects.num_elements);
conditions.fixed_conc_values = zeros(1, defects.num_elements);
conditions.num_fixed_elements = 0;
conditions.indices_of_fixed_elements = [];
conditions.T_dep_fixed_defect_flag = 'Off';
conditions.fixed_defects_concentrations = 0;
conditions.Ef_mu_guesses_supplied_flag = 'Off';
conditions.vib_ent_flag = 'Quantum';
conditions.vibent_T0 = 870;
conditions.site_blocking_flag = 'Off';
conditions.num_sites = 1.91e22*ones(9, 1);
conditions.sth_flag = 1;
conditions.E_relax_sth1 = 0.52;
conditions.E_relax_sth2 = 0.53;
conditions.Boltz_or_FD_flag = 'FD';
conditions.search_method_quiet_flag = 'On';
conditions.T_fullquench = 300;
conditions.kBT_fullquench = conditions.kB*300;
dq = 1.05248e-3*300^2/(300 + 676.975);
conditions.EgT_fullquench = 5 - dq;
conditions.EcT_fullquench = 5;
conditions.EvT_fullquench = dq;
conditions.NcT_fullquench = 1e19;
conditions.NvT_fullquench = 5e20;
conditions.fullquench_EF_search_step_divisor = 5;
conditions.stoich_flag = 'Ga2O3';
end
