%% E03_fixed_composition_fallback_and_feasibility.m
% (1) If Newton does not converge in newton_maxit iterations the solver
%     falls back to nested bisection (EF inside, element mu outside),
%     which always converges when a solution exists.  Forced here with
%     newton_maxit = 2.
% (2) Before solving, a linear program checks that the targets lie inside
%     the cone of compositions the defects can make (a solution exists
%     only then).  Impossible targets stop with an error message:
%     a negative Fe total, and a pair of constraints that are possible
%     one at a time but not together.

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'Ga2O3'))
[conditions, defects] = KROGER_Ga2O3_default_conditions();
el = cellstr(defects.element_names);
iFe = find(strcmp(el, 'Fe'));
iSn = find(strcmp(el, 'Sn'));
conditions.muT_equilibrium(:, iSn) = -5.7;
conditions.muT_equilibrium(:, iFe) = -5.9;
ref = defect_equilibrium_dark(conditions, defects);
tot = (defects.cs_dm'*ref.cs')';

%% (1) fallback
c1 = conditions;
c1.muT_equilibrium(:, [iFe iSn]) = -30;
c1.fixed_conc_flag([iFe iSn]) = 1;
c1.num_fixed_elements = 2;
c1.indices_of_fixed_elements = [iFe iSn];
c1.fixed_conc_values = zeros(1, defects.num_elements);
c1.fixed_conc_values(iFe) = tot(1, iFe);
c1.fixed_conc_values(iSn) = tot(1, iSn);
c1.search_method_flag = 'Newton';
c1.newton_maxit = 2;
tic;
s1 = defect_equilibrium_dark(c1, defects);
fprintf('(1) Newton limited to 2 iterations: %.2f s, fallbacks per T %s\n', toc, mat2str(s1.newton_fallbacks'));
report_check('fallback used at every T (1 = yes)', double(~all(s1.newton_fallbacks)), 0);
report_check('|dEF| at T(1) (eV)', abs(s1.EFn(1) - ref.EFn(1)), 1e-9);
report_check('|d mu_Sn|, |d mu_Fe| at T(1) (eV)', max(abs(s1.mu(1, [iSn iFe]) - ref.mu(1, [iSn iFe]))), 1e-9);

%% (2a) negative Fe total
c2 = c1;
c2.newton_maxit = 100;
c2.fixed_conc_values(iFe) = -1e15;
detected = false;
try
    defect_equilibrium_dark(c2, defects);
catch err
    detected = true;
    fprintf('\n(2a) [Fe] = -1e15: %s\n', err.message);
end
report_check('negative Fe total detected (1 = no)', double(~detected), 0);

%% (2b) joint infeasibility: [Fe] = 1e16 and [Fe] - 2[Sn] = 2e16 need [Sn] < 0
c3 = conditions;
c3.muT_equilibrium(:, [iFe iSn]) = -30;
c3.fixed_conc_flag(iFe) = 1;
c3.num_fixed_elements = 1;
c3.indices_of_fixed_elements = iFe;
c3.fixed_conc_values = zeros(1, defects.num_elements);
c3.fixed_conc_values(iFe) = 1e16;
c3.search_method_flag = 'Newton';
c3.fixed_composition_flag = 'On';
A = zeros(1, defects.num_elements);
A(iFe) = 1;
A(iSn) = -2;
c3.fixed_composition_A = A;
c3.fixed_composition_b = 2e16;
detected = false;
try
    defect_equilibrium_dark(c3, defects);
catch err
    detected = true;
    fprintf('\n(2b) [Fe] = 1e16 and [Fe] - 2[Sn] = 2e16: %s\n', err.message);
end
report_check('joint infeasibility detected (1 = no)', double(~detected), 0);

%% (2c) the same constraints with [Fe] - 2[Sn] = 0 are feasible: [Sn] = 5e15
c3.fixed_composition_b = 0;
s3 = defect_equilibrium_dark(c3, defects);
tot3 = (defects.cs_dm'*s3.cs')';
fprintf('\n(2c) feasible: [Fe] %.4e, [Sn] %.4e cm^-3 (target 5e15)\n', tot3(1, iFe), tot3(1, iSn));
report_check('max rel. error of [Sn] over T', max(abs(tot3(:, iSn)/5e15 - 1)), 1e-8);
