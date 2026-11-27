%% E01_EF_solver_bracketed_Newton.m
% Charge balance at fixed chemical potentials is strictly monotone in EF,
% so it has exactly one root.  The default EF solver ('bracketed_newton')
% brackets it in [Ev - 3, Ec + 3] eV and runs a safeguarded Newton
% iteration on r = ln(Q+) - ln(Q-); the legacy solver ('grid_fzero') does
% a grid search followed by fzero.  Both must give the same EF.
% Cases: beta-Ga2O3 (Varley database), pO2 = 1 atm, 2100..500 K,
%   (1) undoped, (2) Na = 1e17 cm^-3, (3) one fixed defect with
%   site blocking (method 2), and (4) the full quench to 300 K.

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'Ga2O3'))
[conditions, defects] = KROGER_Ga2O3_default_conditions();
Na_list = [0 1e17];
for k = 1:numel(Na_list)
    c = conditions;
    c.Na = Na_list(k);
    c.EF_solver_flag = 'grid_fzero';
    tic;
    a = defect_equilibrium_dark(c, defects);
    ta = toc;
    c.EF_solver_flag = 'bracketed_newton';
    tic;
    b = defect_equilibrium_dark(c, defects);
    tb = toc;
    fprintf('\nNa = %g cm^-3: grid + fzero %.2f s, bracketed Newton %.2f s, iterations per T %s\n', Na_list(k), ta, tb, mat2str(b.newton_iterations'));
    report_check('max |EF(bracketed) - EF(grid + fzero)| (eV)', max(abs(a.EFn - b.EFn)), 1e-9);
    report_check('max |charge balance error|/(n + p + Na)', max(abs(b.charge_bal_err)./(b.n + b.p + c.Na)), 1e-8);

    c.EF_solver_flag = 'grid_fzero';
    tic;
    fa = defect_fullquench_dark(b, c, defects);
    ta = toc;
    c.EF_solver_flag = 'bracketed_newton';
    tic;
    fb = defect_fullquench_dark(b, c, defects);
    tb = toc;
    fprintf('  full quench to 300 K: grid + fzero %.2f s, bracketed Newton %.3f s\n', ta, tb);
    report_check('full quench max |dEF| (eV)', max(abs(fa.EFn - fb.EFn)), 1e-9);
end

%% method 2: a fixed defect concentration, with site blocking
c = conditions;
c.site_blocking_flag = 'On_Infinite';
c.fixed_defects(20) = 1;
c.num_fixed_defects = 1;
c.fixed_defects_concentrations = zeros(defects.num_defects, 1);
c.fixed_defects_concentrations(20) = 1e17;
c.EF_solver_flag = 'grid_fzero';
a = defect_equilibrium_dark(c, defects);
c.EF_solver_flag = 'bracketed_newton';
b = defect_equilibrium_dark(c, defects);
fprintf('\nfixed %s = 1e17 cm^-3 with site blocking: iterations per T %s\n', char(defects.defect_names(20)), mat2str(b.newton_iterations'));
report_check('max |dEF| (eV)', max(abs(a.EFn - b.EFn)), 1e-9);
