%% E21_vibrational_entropy_tables.m
% Per-chargestate formation vibrational entropy vs temperature
% (defects.cs_formation_vibrational_entropy, core/defect_vibrational_TdS.m):
% a chargestate with a table [T (K), dS_vib (kB)] uses it, interpolated
% linearly in T and held at the end values, in place of the per-atom
% estimate.  Checks on the beta-Ga2O3 KROGER.D3RP1D database:
%   (1) interpolation and holding: a two-point table gives the exact
%       linear values inside and the end values outside
%   (2) tables equal to the per-atom estimate (10 K grid) reproduce it, in
%       the formation energies and in the equilibrium of kinetic_equilibrium
%       and of KROGER.EQ
%   (3) adding 2 kB to the V_Ga2^-3 table lowers its formation energy by
%       exactly 2*kBT (at fixed EF and mu its concentration rises by e^2,
%       and its -2/-3 level moves by 2*kBT)
%   (4) KROGER.EQ and kinetic_equilibrium both read the tables: they agree
%       with the modified table
%   (5) vib_ent_flag = 'Off' turns the tables off too; a table whose
%       temperatures do not increase is refused
% Fixed chemical potentials (T_dep_matrix_mu_flag = 'Off'), so the G
% thermochemistry functions are not needed.

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
[conditions, defects, rxns] = D3RP_Ga2O3_setup();
conditions.T_dep_matrix_mu_flag = 'Off';
T = 1500;
kT = conditions.kB*T;
iGa = find(strcmp(defects.element_names, 'Ga'));
iO = find(strcmp(defects.element_names, 'O'));
iSn = find(strcmp(defects.element_names, 'Sn'));
Sn_total = 1e18;
[mu_Ga, mu_O] = D3RP_Ga2O3_chem_potentials(T, conditions.ambient_left, conditions);
mu = -Inf(1, defects.num_elements);
mu(iGa) = mu_Ga;
mu(iO) = mu_O;
mu(iSn) = NaN;
TdS_estimate = defect_vibrational_TdS(defects, conditions, kT, T);

%% (1) interpolation and holding
fprintf('(1) a two-point table [1000 K 1 kB; 2000 K 3 kB] for V_Ga2^-3\n');
k_test = find(strcmp(defects.cs_names, 'V_{Ga2}^{-3}'));
defects_two_point = defects_db_set_vibrational_entropy(defects, 'V_{Ga2}^{-3}', [1000 1; 2000 3]);
worst = 0;
for T_check = [500 1250 1500 2500]
    S_expected = min(max(1 + 2*(T_check - 1000)/1000, 1), 3);
    TdS_check = defect_vibrational_TdS(defects_two_point, conditions, conditions.kB*T_check, T_check);
    worst = max(worst, abs(TdS_check(k_test) - conditions.kB*T_check*S_expected));
end
report_check('max |T*dS - kBT*S_expected| at 500, 1250, 1500, 2500 K (eV)', worst, 1e-14);

%% (2) tables equal to the per-atom estimate
fprintf('\n(2) every chargestate with a table equal to the per-atom estimate (10 K grid) at %.0f K\n', T);
T_grid = (200:10:2500)';
S_grid = zeros(numel(T_grid), defects.num_cs);
for m = 1:numel(T_grid)
    S_grid(m, :) = defect_vibrational_TdS(defects, conditions, conditions.kB*T_grid(m), T_grid(m))'/(conditions.kB*T_grid(m));
end
tables = cell(1, defects.num_cs);
for k = 1:defects.num_cs
    tables{k} = [T_grid S_grid(:, k)];
end
defects_tabulated = defects_db_set_vibrational_entropy(defects, defects.cs_names(:)', tables);
T_between = 1503;
TdS_between = defect_vibrational_TdS(defects, conditions, conditions.kB*T_between, T_between);
TdS_between_tabulated = defect_vibrational_TdS(defects_tabulated, conditions, conditions.kB*T_between, T_between);
report_check('max |T*dS(table) - T*dS(estimate)| between grid points, 1503 K (eV)', max(abs(TdS_between_tabulated - TdS_between)), 1e-4);
model = kinetic_network(defects, conditions, T, rxns);
model_tabulated = kinetic_network(defects_tabulated, conditions, T, rxns);
equilibrium = kinetic_equilibrium(model, conditions, T, mu, iSn, Sn_total);
equilibrium_tabulated = kinetic_equilibrium(model_tabulated, conditions, T, mu, iSn, Sn_total);
big = equilibrium.c(:) > 1e8;
report_check('kinetic_equilibrium: max |ln(c_table/c_estimate)| (c > 1e8)', max(abs(log(equilibrium_tabulated.c(big)./equilibrium.c(big)))), 1e-9);

%% KROGER.EQ on the database file as stored (as in E11), same tables
stored = load(fullfile('..', 'D3RP', conditions.defect_db_fname));
kroger_defects = stored.defects;
kroger_defects_tabulated = defects_db_set_vibrational_entropy(kroger_defects, kroger_defects.cs_names(:)', tables);
kroger_conditions = conditions;
kroger_conditions.T_equilibrium = T;
kroger_conditions.num_T_equilibrium = 1;
kroger_conditions.kBT_equilibrium = kT;
kroger_conditions.EgT_equilibrium = model.bands.Eg;
kroger_conditions.EcT_equilibrium = model.bands.Ec;
kroger_conditions.EvT_equilibrium = model.bands.Ev;
kroger_conditions.NcT_equilibrium = model.bands.Nc;
kroger_conditions.NvT_equilibrium = model.bands.Nv;
kroger_conditions.num_elements = defects.num_elements;
kroger_conditions.muT_equilibrium = -30*ones(1, defects.num_elements);
kroger_conditions.muT_equilibrium(iGa) = mu_Ga;
kroger_conditions.muT_equilibrium(iO) = mu_O;
kroger_conditions.Nd = 0;
kroger_conditions.Na = 0;
kroger_conditions.fixed_defects = zeros(defects.num_defects, 1);
kroger_conditions.num_fixed_defects = 0;
kroger_conditions.T_dep_fixed_defect_flag = 'Off';
kroger_conditions.fixed_defects_concentrations = 0;
kroger_conditions.fixed_conc_flag = zeros(1, defects.num_elements);
kroger_conditions.fixed_conc_flag(iSn) = 1;
kroger_conditions.fixed_conc_values = zeros(1, defects.num_elements);
kroger_conditions.fixed_conc_values(iSn) = Sn_total;
kroger_conditions.num_fixed_elements = 1;
kroger_conditions.indices_of_fixed_elements = iSn;
kroger_conditions.search_method_flag = 'Newton';
kroger_conditions.Ef_mu_guesses_supplied_flag = 'Off';
kroger_conditions.site_blocking_flag = 'Off';
kroger_conditions.host_element_names = {'Ga', 'O'};
kroger_conditions.host_element_sites = {[1 2], [3 4 5]};
kroger = KROGER.EQ(kroger_conditions, kroger_defects);
kroger_tabulated = KROGER.EQ(kroger_conditions, kroger_defects_tabulated);
big_cs = kroger.cs(:) > 1e8;
report_check('KROGER.EQ: max |ln(c_table/c_estimate)| (c > 1e8)', max(abs(log(kroger_tabulated.cs(big_cs)./kroger.cs(big_cs)))), 1e-6);

%% (3) 2 kB more for V_Ga2^-3
fprintf('\n(3) V_Ga2^-3 table = per-atom estimate + 2 kB\n');
tables_shifted = tables;
tables_shifted{k_test}(:, 2) = tables_shifted{k_test}(:, 2) + 2;
defects_shifted = defects_db_set_vibrational_entropy(defects, defects.cs_names(:)', tables_shifted);
model_shifted = kinetic_network(defects_shifted, conditions, T, rxns);
i_test = find(strcmp(model.names, 'V_{Ga2}^{-3}'));
i_level = find(strcmp(model.names, 'V_{Ga2}^{-2}'));
report_check('|g(shifted) - g(table) + 2*kBT| (eV)', abs(model_shifted.g(i_test) - model_tabulated.g(i_test) + 2*kT), 1e-12);
level_shift = (model_shifted.g(i_test) - model_shifted.g(i_level)) - (model_tabulated.g(i_test) - model_tabulated.g(i_level));
fprintf('    -2/-3 level of V_Ga2 moves by %.4f eV (2*kBT = %.4f eV)\n', -level_shift, 2*kT);
equilibrium_shifted = kinetic_equilibrium(model_shifted, conditions, T, mu, iSn, Sn_total);

%% (4) both engines read the tables
fprintf('\n(4) KROGER.EQ and kinetic_equilibrium with the shifted table\n');
kroger_shifted = KROGER.EQ(kroger_conditions, defects_db_set_vibrational_entropy(kroger_defects, kroger_defects.cs_names(:)', tables_shifted));
c_kinetic_cs = equilibrium_shifted.c(model_shifted.cs_map(1:defects.num_cs));
c_kinetic_cs = c_kinetic_cs(:);
c_kroger_cs = kroger_shifted.cs(:);
big_shifted = c_kroger_cs > 1e8;
report_check('max |ln(c_KROGER.EQ/c_kinetic)| (c > 1e8)', max(abs(log(c_kroger_cs(big_shifted)./c_kinetic_cs(big_shifted)))), 1e-6);
fprintf('    V_Ga2^-3: %.3e -> %.3e cm^-3; Ec - EF %.4f -> %.4f eV\n', equilibrium_tabulated.c(i_test), equilibrium_shifted.c(i_test), model.bands.Ec - equilibrium_tabulated.EF, model.bands.Ec - equilibrium_shifted.EF);

%% (5) 'Off' and a bad table
fprintf('\n(5) vib_ent_flag = ''Off''; a bad table\n');
conditions_off = conditions;
conditions_off.vib_ent_flag = 'Off';
report_check('max |T*dS| with tables and vib_ent_flag Off (eV)', max(abs(defect_vibrational_TdS(defects_shifted, conditions_off, kT, T))), 0);
refused = false;
try
    defects_db_set_vibrational_entropy(defects, 'V_{Ga2}^{-3}', [1000 1; 900 2]);
catch
    refused = true;
end
report_check('a table with decreasing T is refused (0 = refused)', double(~refused), 0);
