%% KROGER_kinetic_SQ_CdTe_Te_precipitates_script.m
% Te precipitation in CdTe on cooling (0D kinetic SQ, core/kinetic_SQ.m):
% Te interstitials that cannot reach a free surface in time become
% supersaturated as their solubility falls, and nucleate and grow
% elemental-Te precipitates (core/ppt_new.m).  Compares a 2 um film and a
% 2 mm wafer, with and without seed precipitates (heterogeneous sites).
%
% Placeholders: the reaction parameters (rxns_generate defaults), the
% precipitate parameters below, the Te-rich ambient mu_Te = 0 and the
% chemical potential of Te in the precipitate g_unit = 0 (replace by the
% thermochemistry G functions, e.g. ppts.g_unit_function = 'my_G_Te_wrapper').
%
% Mike Scarpulla group / KROGER, November 2026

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
conditions.T_anneal = 1173;          % only used to print the reaction table

%% reaction database: standard network (placeholders)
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

%% Te precipitates
ppts = ppt_new('Te_ppt');
ppts.unit_element_names = {'Te'};
ppts.unit_element_counts = 1;
ppts.Omega = 3.40e-23;               % cm^3 per Te atom in elemental Te
ppts.gamma = [];                     % [] = consistent with the Te_i formation energy (see ppt_new)
ppts.g_unit_T = 300;                 % mu_Te in the precipitate (eV/atom, KROGER reference): placeholder
ppts.g_unit = 0;
ppts.attach_names = {'Te_{I,split}'};
ppts.N_explicit = 50;
ppts.N_max = 1e9;
ppts.bin_ratio = 1.25;

%% cooling 1173 K -> 300 K at 1 K/s, Te-rich ambient (mu_Te = 0, mu_Cd = mu_CdTe)
conditions.kSQ_time = [0 873];
conditions.kSQ_T = [1173 300];
conditions.kSQ_t_out = linspace(0, 873, 98);
conditions.kSQ_mu_T = 300;
conditions.kSQ_mu = [-0.9 0];

%% seed precipitates (heterogeneous nucleation sites): 1e10 cm^-3 of ~1000 atoms
m0 = kinetic_network(defects, conditions, 1173, rxns);
pz0 = ppt_setup(ppts, m0, defects);
seed = zeros(pz0.nz, 1);
kseed = find(pz0.cell_a <= 1000 & pz0.cell_b >= 1000);
seed(kseed) = 1e10;

cases = {'2 mm wafer, no precipitates', 0.2, false, []; '2 mm wafer, homogeneous nucleation', 0.2, true, []; '2 mm wafer, 1e10 cm^-3 seeds', 0.2, true, seed; '2 um film, 1e10 cm^-3 seeds', 2e-4, true, seed};
res = cell(size(cases, 1), 1);
for ic = 1:size(cases, 1)
    c1 = conditions;
    c1.kSQ_slab_thickness = cases{ic, 2};
    c1.kSQ_init_ppt = cases{ic, 4};
    if cases{ic, 3}
        s = kinetic_SQ(c1, defects, rxns, ppts);
    else
        s = kinetic_SQ(c1, defects, rxns, []);
    end
    iTi = find(strcmp(s.fam_names, 'Te_{I,split}'));
    fprintf('%-36s final Te_i %.3e cm^-3', cases{ic, 1}, s.Cfam(iTi, end));
    if cases{ic, 3}
        fprintf(', precipitates %.3e cm^-3, <r> %.2f nm, Te in precipitates %.3e cm^-3', s.ppt_number(end), s.ppt_mean_radius_nm(end), s.ppt_units(end));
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
    if isfield(s, 'ppt_units')
        semilogy(s.T, max(s.ppt_units, 1), '--', 'LineWidth', 1.5, 'DisplayName', ['Te in ppt: ' cases{ic, 1}])
    end
end
iTeq = find(strncmp(res{1}.names, 'Te_{I', 5));
semilogy(res{1}.T, sum(res{1}.c_equilibrium(iTeq, :), 1), 'k:', 'LineWidth', 1.5, 'DisplayName', 'Te_i solubility (equilibrium)')
set(gca, 'XDir', 'reverse')
xlabel('T (K)')
ylabel('cm^{-3}')
legend('Location', 'southwest')
title('CdTe cooled at 1 K/s from 1173 K, Te-rich')

save('KROGER_kinetic_SQ_CdTe_Te_precipitates_result.mat', 'res', 'cases', 'conditions', 'defects', 'rxns', 'ppts');
