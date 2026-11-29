%% E12_D3RP_CdTe_denuded_zone.m
% KROGER.D3RP1D with precipitates: a 200 um CdTe wafer, quenched from
% equilibrium at 1173 K (Te-rich), annealed at 900 K for 1000 s with
% 1e12 cm^-3 seed Te precipitates of ~1000 atoms.  Near the surfaces Te_i
% escape and the precipitates dissolve (a denuded zone); in the interior
% the precipitates take up the excess Te_i.  Placeholder CdTe
% parameters; about 10 min in Octave.
% Expected: precipitates dissolved within ~10 um of the surface (a denuded
% zone), coarsened but kept in the interior.

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))
addpath(fullfile('..', 'D3RP'))
[conditions, defects, rxns, precips] = CdTe_kinetic_setup(false);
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
conditions.solver.verbose = 0;
conditions.T_anneal = 900;
conditions.ambient_mu_function = 'D3RP_constant_ambient_mu';
conditions.ambient_left = [-0.9 0];
conditions.ambient_right = [-0.9 0];
conditions.ambient_init = [-0.9 0];
conditions.init_mode = 'fullquench';
conditions.T_init = 1173;
conditions.fixed_element_names = {};
conditions.fixed_element_concs = [];
precips.N_explicit = 20;
precips.N_max = 1e7;
precips.bin_ratio = 1.5;
m0 = kinetic_network(defects, conditions, 900, rxns);
precips_cells0 = precips_setup(precips, m0, defects);
seed = zeros(precips_cells0.nz, 1);
k = find(precips_cells0.cell_a <= 1000 & precips_cells0.cell_b >= 1000);
seed(k) = 1e12;
conditions.precips_init_cells = seed;
tic;
sol = KROGER.D3RP1D(conditions, defects, rxns, precips);
fprintf('1D CdTe at 900 K with Te precipitates: %.0f s, %d steps\n', toc, sol.nsteps);
P = sol.prof(end);
iTi = find(strcmp(m0.fam_names, 'Te_{I,split}'));
d = P.depth_um;
depth_list = [0 1 5 10 20 40 60 100];
for xq = depth_list
    [~, j] = min(abs(d - xq));
    fprintf('  depth %6.2f um: Te_i %.3e  precipitates %.3e cm^-3  <r> %.2f nm  Te in precipitates %.3e\n', d(j), P.Cfam(j, iTi), P.precips_number(j), P.precips_mean_radius_nm(j), P.precips_units(j));
end
[~, js] = min(abs(d - 0));
[~, jc] = min(abs(d - 100));
report_check('denuded: Te in precipitate at the surface / at the centre', P.precips_units(js)/P.precips_units(jc), 1e-2);
report_check('interior keeps precipitates: |ln(N_precips(centre)/1e12)| < ln 10', abs(log(P.precips_number(jc)/1e12)), log(10));
