%% E02_fixed_composition_Newton.m
% Fixed element totals (and fixed linear combinations such as the host
% stoichiometry deviation) are solved by a Newton iteration on
% x = [EF; s], mu = mu0 + A'*s, minimizing a convex potential with an
% Armijo line search (core/README_fixed_composition.md).  Test: compute a
% reference equilibrium at known mu (Sn, Fe dopants in beta-Ga2O3), take
% its element totals as targets, start far away (mu = -30 eV) and recover
% EF and mu.
%   case 1: fixed Sn and Fe totals (T-independent targets)
%   case 2: fixed host composition [O] - 1.5[Ga] at every T, starting
%           0.7 eV off along the host line 2 mu_Ga + 3 mu_O = const
%   case 3: host composition + Sn + Fe together (one temperature)

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'Ga2O3'))
[conditions, defects] = KROGER_Ga2O3_default_conditions();
el = cellstr(defects.element_names);
iGa = find(strcmp(el, 'Ga'));
iO = find(strcmp(el, 'O'));
iFe = find(strcmp(el, 'Fe'));
iSn = find(strcmp(el, 'Sn'));
conditions.muT_equilibrium(:, iSn) = -5.7;
conditions.muT_equilibrium(:, iFe) = -5.9;
ref = defect_equilibrium_dark(conditions, defects);
tot = (defects.cs_dm'*ref.cs')';
a_host = zeros(1, defects.num_elements);
a_host(iGa) = -1.5;
a_host(iO) = 1;
delta = tot*a_host';
fprintf('reference at %d K: [Sn] = %.3e, [Fe] = %.3e cm^-3\n', conditions.T_equilibrium(1), tot(1, iSn), tot(1, iFe));

%% case 1
c1 = conditions;
c1.muT_equilibrium(:, [iFe iSn]) = -30;
c1.fixed_conc_flag([iFe iSn]) = 1;
c1.num_fixed_elements = 2;
c1.indices_of_fixed_elements = [iFe iSn];
c1.fixed_conc_values = zeros(1, defects.num_elements);
c1.fixed_conc_values(iFe) = tot(1, iFe);
c1.fixed_conc_values(iSn) = tot(1, iSn);
c1.search_method_flag = 'Newton';
tic;
s1 = defect_equilibrium_dark(c1, defects);
tot1 = (defects.cs_dm'*s1.cs')';
fprintf('\ncase 1 (fixed Sn, Fe): %.2f s, Newton iterations per T %s\n', toc, mat2str(s1.newton_iterations'));
report_check('|dEF| at T(1) (eV)', abs(s1.EFn(1) - ref.EFn(1)), 1e-10);
report_check('|d mu_Sn|, |d mu_Fe| at T(1) (eV)', max(abs(s1.mu(1, [iSn iFe]) - ref.mu(1, [iSn iFe]))), 1e-10);
report_check('max rel. error of the Sn and Fe totals at all T', max(max(abs(tot1(:, [iSn iFe])./tot(1, [iSn iFe]) - 1))), 1e-8);

%% case 2
c2 = c1;
c2.fixed_composition_flag = 'On';
c2.fixed_composition_A = a_host;
c2.fixed_composition_b = delta;
c2.fixed_composition_host_coeffs = zeros(1, defects.num_elements);
c2.fixed_composition_host_coeffs(iGa) = 2;
c2.fixed_composition_host_coeffs(iO) = 3;
c2.fixed_conc_flag(:) = 0;
c2.num_fixed_elements = 0;
c2.indices_of_fixed_elements = [];
c2.muT_equilibrium(:, [iFe iSn]) = ref.mu(:, [iFe iSn]);
c2.muT_equilibrium(:, [iGa iO]) = ref.mu(:, [iGa iO]) + 0.7*[-1.5 1];
tic;
s2 = defect_equilibrium_dark(c2, defects);
fprintf('\ncase 2 (host composition): %.2f s, Newton iterations per T %s\n', toc, mat2str(s2.newton_iterations'));
report_check('max |dEF| over T (eV)', max(abs(s2.EFn - ref.EFn)), 1e-9);
report_check('max |d mu_Ga|, |d mu_O| over T (eV)', max(max(abs(s2.mu(:, [iGa iO]) - ref.mu(:, [iGa iO])))), 1e-9);

%% case 3
c3 = c2;
c3.fixed_conc_flag([iFe iSn]) = 1;
c3.num_fixed_elements = 2;
c3.indices_of_fixed_elements = [iFe iSn];
c3.muT_equilibrium(:, [iFe iSn]) = -30;
c3.T_equilibrium = conditions.T_equilibrium(1);
c3.num_T_equilibrium = 1;
c3.kBT_equilibrium = conditions.kBT_equilibrium(1);
c3.EgT_equilibrium = conditions.EgT_equilibrium(1);
c3.EcT_equilibrium = conditions.EcT_equilibrium(1);
c3.EvT_equilibrium = conditions.EvT_equilibrium(1);
c3.NcT_equilibrium = conditions.NcT_equilibrium(1);
c3.NvT_equilibrium = conditions.NvT_equilibrium(1);
c3.muT_equilibrium = c3.muT_equilibrium(1, :);
c3.fixed_composition_b = delta(1);
s3 = defect_equilibrium_dark(c3, defects);
fprintf('\ncase 3 (host + Sn + Fe at %d K): %d Newton iterations\n', c3.T_equilibrium, s3.newton_iterations);
report_check('|dEF| (eV)', abs(s3.EFn - ref.EFn(1)), 1e-9);
report_check('max |d mu| of Ga, O, Fe, Sn (eV)', max(abs(s3.mu([iGa iO iFe iSn]) - ref.mu(1, [iGa iO iFe iSn]))), 1e-9);
