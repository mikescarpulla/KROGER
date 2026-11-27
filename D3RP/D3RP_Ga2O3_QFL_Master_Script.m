%% D3RP_Ga2O3_QFL_Master_Script.m
% Steady-state defect chargestates and self-trapped carriers in beta-Ga2O3
% for given quasi-Fermi levels of band electrons and holes (illumination
% or injection), using the KROGER defect database and the rxns reaction
% database (capture/emission/trapping kinetics with detailed balance).
% Run section by section (as with KROGER) or all at once.

%% clear workspace and figures
clear all
close all
clc

%% KROGER core (shared carrier statistics, Fermi-Dirac functions) on the path
addpath(fullfile('..', 'core'))

%% physical constants (same as KROGER)
conditions.q = 1.602176565e-19;
conditions.h = 6.62606957e-34;
conditions.kB = 8.6173324e-5;
conditions.mo = 9.1093837e-31;
conditions.eps0 = 8.8541878128e-14;    % F/cm

%% databases
conditions.defect_db_fname = 'Ga2O3_D3RP_defects_11262026.mat';
conditions.rxns_db_fname = 'Ga2O3_D3RP_rxns_11262026.mat';
defects = defects_db_load(conditions.defect_db_fname);

%% conditions
D3RP_Ga2O3_Set_Material_Conditions
D3RP_Ga2O3_Set_Thermo_Conditions
D3RP_Ga2O3_Set_Kinetic_Conditions
D3RP_Ga2O3_Set_QFL_Conditions
rxns = rxns_load(conditions.rxns_db_fname, defects, conditions);

%% steady state for every pair of quasi-Fermi levels
D3RP_qfl = D3RP_qfl_steady_state(conditions, defects, rxns);
fprintf('%d cases, Newton iterations %d to %d, largest residual %.1e\n', numel(D3RP_qfl.EFn), min(D3RP_qfl.iterations), max(D3RP_qfl.iterations), max(D3RP_qfl.residual));

%% save
save_fname = sprintf('D3RP_Ga2O3_QFL_T%dK.mat', round(conditions.qfl_T));
save(save_fname, 'D3RP_qfl', 'conditions', 'defects', 'rxns', '-v7');
fprintf('Saved results to %s\n', save_fname);

%% plot: carriers, recombination and the main defect chargestates vs QFL splitting
sp = kinetic_species(defects, conditions, conditions.qfl_T);
dEF = D3RP_qfl.EFn - D3RP_qfl.EFp;
figure(1)
clf
hold on
for kc = 1:sp.ncar
    plot(dEF, D3RP_qfl.C(:, sp.icar(kc)), 'LineWidth', 1.5, 'DisplayName', sp.names{sp.icar(kc)});
end
plot(dEF, abs(D3RP_qfl.U_SRH), 'k--', 'DisplayName', '|U_{SRH}| (cm^{-3}s^{-1})');
hold off
set(gca, 'YScale', 'log')
xlabel('E_{Fn} - E_{Fp} (eV)')
ylabel('Concentration (cm^{-3})')
legend('Location', 'best')
grid on

figure(2)
clf
hold on
Cmax = max(D3RP_qfl.C, [], 1);
big = find((sp.carrier == 0) & (Cmax' > 1e-3*max(D3RP_qfl.Cfam_target)));
for k = big(:)'
    plot(dEF, D3RP_qfl.C(:, k), 'LineWidth', 1.5, 'DisplayName', sp.names{k});
end
hold off
set(gca, 'YScale', 'log')
xlabel('E_{Fn} - E_{Fp} (eV)')
ylabel('Concentration (cm^{-3})')
title('Defect chargestates')
legend('Location', 'best')
grid on
