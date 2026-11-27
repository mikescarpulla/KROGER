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

%% physical constants (same as KROGER)
conditions.q = 1.602176565e-19;
conditions.h = 6.62606957e-34;
conditions.kB = 8.6173324e-5;
conditions.mo = 9.1093837e-31;
conditions.eps0 = 8.8541878128e-14;

%% defect database (native defects of CdTe)
defects = defects_db_load(fullfile('..', 'CdTe', 'CdTe_Intuon_natives.mat'));
% negative-U centers (V_Te: +2/0, Te_Cd: 0/-2) skip a charge state; insert
% the metastable intermediates so every charge change is a one-carrier
% capture/emission step (U = effective correlation energy, placeholder)
defects = defects_db_insert_intermediates(defects, 'all', -0.3);

%% material conditions
conditions.vib_ent_flag = 'Off';
conditions.T_dep_bands_flag = 'On';
conditions.TRef = 300;
conditions.Eg0 = 1.606;
conditions.varshini_a = 4.0e-4;
conditions.varshini_b = 160;
conditions.EcT_fraction = 0.5;
conditions.NcRef = 7.5e17;
conditions.NvRef = 1.8e19;
conditions.EgRef = 1.5;
conditions.EvRef = 0;
conditions.Boltz_or_FD_flag = 'Hybrid';
conditions.FD_threshold_kT = 3;
conditions.FD_blend_kT = 1;
conditions.eps_r = 10.4;
conditions.num_sites = 1.47e22*ones(4, 1);
conditions.carrier_names = {'e^{-}', 'h^{+}'};
conditions.carrier_kind = {'band', 'band'};
conditions.carrier_q = [-1 1];
conditions.carrier_band_ref = {'CB', 'VB'};
conditions.carrier_dE = [0 0];
conditions.carrier_N_ratio = [1 1];
conditions.carrier_site_index = [NaN NaN];
conditions.carrier_degen = [1 1];
conditions.carrier_mstar_th = [0.1 0.8];
conditions.carrier_mu300 = [1000 80];
conditions.carrier_mu_Texp = [-1.5 -1.5];
conditions.carrier_hop_D0 = [NaN NaN];
conditions.carrier_hop_Em = [NaN NaN];
conditions.mediated_diffusion_flag = 'Off';
conditions.kinetic_defect_list = {};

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

%% reactions (standard network, placeholders)
gen.nu0_attempt = 1e13;
gen.r_capture_cm = 0.5e-7;
gen.coulomb_flag = 1;
gen.complex_dissociation_flag = 'DetailedBalance';
gen.frenkel_flag = 'On';
gen.B_rad = 1e-10;
gen.relax_Ea = 0.5;
gen.interband_k0 = 1e13;
gen.polaron_nu0 = 1e13;
gen.polaron_E_trap = [NaN NaN];
gen.polaron_sigma = [NaN NaN];
rl = rxns_generate(defects, conditions, gen);
rxns = rxns_finalize(rl, defects, conditions, 'CdTe_Intuon_natives.mat');

%% Te precipitates (a coarser size grid than the 0D example keeps the 1D run fast)
precips = precips_new('Te_precips');
precips.unit_element_names = {'Te'};
precips.unit_element_counts = 1;
precips.Omega = 3.40e-23;
precips.gamma = [];
precips.g_unit_T = 300;
precips.g_unit = 0;
precips.attach_names = {'Te_{I,split}'};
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
