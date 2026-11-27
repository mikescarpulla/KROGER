%% D3RP_CdTe_Te_precipitates_example.m
% 1D isothermal anneal of a CdTe wafer with Te precipitates
% (core/precips_*.m solved at every node): the wafer is equilibrated at 1173 K
% (Te-rich), quenched to 900 K (defect totals frozen) and annealed with
% Te-rich surfaces.  Te interstitials near the surfaces escape to them and
% the precipitates there dissolve (denuded zone); deeper in the wafer the
% supersaturated Te_i are absorbed by the precipitates, which coarsen.
% Seed precipitates (1e12 cm^-3 of ~1000 atoms) stand in for heterogeneous
% nucleation sites; homogeneous nucleation is included as well.
% All reaction and precipitate parameters are placeholders.
%
% Mike Scarpulla group / D3RP, November 2026

clear all
clc

addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))

%% CdTe: constants, native defects with the negative-U intermediates (V_Te,
% Te_Cd), material and carrier parameters, standard reaction network and
% the Te precipitate definition (CdTe/CdTe_kinetic_setup.m; placeholders)
[conditions, defects, rxns, precips] = CdTe_kinetic_setup(true);

%% anneal, initial state and surfaces
conditions.T_anneal = 900;
conditions.init_mode = 'fullquench';      % equilibrium at T_init with ambient_init, totals frozen
conditions.T_init = 1173;
% Te-rich ambient with fixed chemical potentials [mu_Cd mu_Te]: mu_Te = 0,
% mu_Cd = mu_CdTe (placeholder), during growth and at both faces
conditions.ambient_mu_function = 'D3RP_constant_ambient_mu';
conditions.ambient_init = [-0.9 0];
conditions.ambient_left = [-0.9 0];
conditions.ambient_right = [-0.9 0];
conditions.fixed_element_names = {};
conditions.fixed_element_concs = [];

%% geometry, surfaces and solver
D3RP_Set_Solver_Defaults
conditions.thickness_um = 200;
conditions.mesh_h0_nm = 1;
conditions.mesh_ratio = 1.15;
conditions.mesh_hmax_um = 5;
conditions.symmetry_flag = 'On';
conditions.EFs_ref = 'bulk';
conditions.EFs_left_eV = 0;
conditions.EFs_right_eV = 0;
conditions.surface_exchange_flag = 'Dirichlet';
conditions.surface_velocity_cm_s = 1;
conditions.surface_growth_flag = 'Off';
conditions.t_out = logspace(-6, 3, 19);

%% Te precipitates: a coarser size grid than the 0D example keeps the 1D run fast
precips.N_explicit = 20;
precips.N_max = 1e7;
precips.bin_ratio = 1.5;
m0 = kinetic_network(defects, conditions, conditions.T_anneal, rxns);
precips_cells0 = precips_setup(precips, m0, defects);
seed = zeros(precips_cells0.nz, 1);
kseed = find(precips_cells0.cell_a <= 1000 & precips_cells0.cell_b >= 1000);
seed(kseed) = 1e12;
conditions.precips_init_cells = seed;
conditions.precips_k2_other = 0;              % other sinks (dislocations), cm^-2

%% run
D3RP_sol = D3RP_run_anneal(conditions, defects, rxns, precips);
P = D3RP_sol.prof(end);
iTi = find(strcmp(m0.fam_names, 'Te_{I,split}'));
for xq = [0 1 5 10 20 40 100]
    [~, j] = min(abs(P.depth_um - xq));
    fprintf('depth %6.2f um: Te_i %.3e  precipitates %.3e cm^-3  <r> %.2f nm  Te in precipitates %.3e cm^-3\n', P.depth_um(j), P.Cfam(j, iTi), P.precips_number(j), P.precips_mean_radius_nm(j), P.precips_units(j));
end

figure(1)
clf
semilogy(P.depth_um, P.Cfam(:, iTi), 'LineWidth', 1.5)
hold on
semilogy(P.depth_um, max(P.precips_units, 1), '--', 'LineWidth', 1.5)
semilogy(P.depth_um, max(P.precips_number, 1), ':', 'LineWidth', 1.5)
xlabel('depth (\mum)')
ylabel('cm^{-3}')
legend('Te_i', 'Te in precipitates', 'precipitates', 'Location', 'southeast')
title(sprintf('CdTe, %g s at %g K after a quench from %g K', conditions.t_out(end), conditions.T_anneal, conditions.T_init))
save('D3RP_CdTe_Te_precipitates_result.mat', 'D3RP_sol', 'conditions', 'defects', 'rxns', 'precips');
