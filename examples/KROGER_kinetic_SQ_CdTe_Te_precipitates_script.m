%% KROGER_kinetic_SQ_CdTe_Te_precipitates_script.m
% Te precipitation in CdTe on cooling (0D kinetic SQ, core/kinetic_SQ.m):
% Te interstitials that cannot reach a free surface in time become
% supersaturated as their solubility falls, and nucleate and grow
% elemental-Te precipitates (core/precips_new.m).  Compares a 2 um film and a
% 2 mm wafer, with and without seed precipitates (heterogeneous sites).
%
% Placeholders: the reaction parameters (rxns_generate defaults), the
% precipitate parameters below, the Te-rich ambient mu_Te = 0 and the
% chemical potential of Te in the precipitate g_unit = 0 (replace by the
% thermochemistry G functions, e.g. precips.g_unit_function = 'my_G_Te_wrapper').
%
% Mike Scarpulla group / KROGER, November 2026

clear all
clc

addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))

%% CdTe: constants, native defects with the negative-U intermediates, material
% and carrier parameters, standard reaction network and the Te precipitate
% definition (CdTe/CdTe_kinetic_setup.m; placeholders, see there)
[conditions, defects, rxns, precips] = CdTe_kinetic_setup(true);

%% cooling 1173 K -> 300 K at 1 K/s, Te-rich ambient (mu_Te = 0, mu_Cd = mu_CdTe)
conditions.kSQ_time = [0 873];
conditions.kSQ_T = [1173 300];
conditions.kSQ_t_out = linspace(0, 873, 98);
conditions.kSQ_mu_T = 300;
conditions.kSQ_mu = [-0.9 0];

%% seed precipitates (heterogeneous nucleation sites): 1e10 cm^-3 of ~1000 atoms
m0 = kinetic_network(defects, conditions, 1173, rxns);
precips_cells0 = precips_setup(precips, m0, defects);
seed = zeros(precips_cells0.nz, 1);
kseed = find(precips_cells0.cell_a <= 1000 & precips_cells0.cell_b >= 1000);
seed(kseed) = 1e10;

cases = {'2 mm wafer, no precipitates', 0.2, false, []; '2 mm wafer, homogeneous nucleation', 0.2, true, []; '2 mm wafer, 1e10 cm^-3 seeds', 0.2, true, seed; '2 um film, 1e10 cm^-3 seeds', 2e-4, true, seed};
res = cell(size(cases, 1), 1);
for ic = 1:size(cases, 1)
    c1 = conditions;
    c1.kSQ_slab_thickness = cases{ic, 2};
    c1.kSQ_init_precips = cases{ic, 4};
    if cases{ic, 3}
        s = kinetic_SQ(c1, defects, rxns, precips);
    else
        s = kinetic_SQ(c1, defects, rxns, []);
    end
    iTi = find(strcmp(s.fam_names, 'Te_{I,split}'));
    fprintf('%-36s final Te_i %.3e cm^-3', cases{ic, 1}, s.Cfam(iTi, end));
    if cases{ic, 3}
        fprintf(', precipitates %.3e cm^-3, <r> %.2f nm, Te in precipitates %.3e cm^-3', s.precips_number(end), s.precips_mean_radius_nm(end), s.precips_units(end));
    end
    fprintf('\n');
    res{ic} = s;
end

%% plot Te_i and Te in precipitates vs T
figure(1)
clf
for ic = 1:numel(res)
    s = res{ic};
    iTi = find(strcmp(s.fam_names, 'Te_{I,split}'));
    semilogy(s.T, s.Cfam(iTi, :), 'LineWidth', 1.5, 'DisplayName', ['Te_i: ' cases{ic, 1}])
    hold on
    if isfield(s, 'precips_units')
        semilogy(s.T, max(s.precips_units, 1), '--', 'LineWidth', 1.5, 'DisplayName', ['Te in precipitate: ' cases{ic, 1}])
    end
end
iTeq = find(strncmp(res{1}.names, 'Te_{I', 5));
semilogy(res{1}.T, sum(res{1}.c_equilibrium(iTeq, :), 1), 'k:', 'LineWidth', 1.5, 'DisplayName', 'Te_i solubility (equilibrium)')
set(gca, 'XDir', 'reverse')
xlabel('T (K)')
ylabel('cm^{-3}')
legend('Location', 'southwest')
title('CdTe cooled at 1 K/s from 1173 K, Te-rich')

save('KROGER_kinetic_SQ_CdTe_Te_precipitates_result.mat', 'res', 'cases', 'conditions', 'defects', 'rxns', 'precips');
