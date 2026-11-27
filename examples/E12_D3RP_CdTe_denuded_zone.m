%% E12_D3RP_CdTe_denuded_zone.m
% D3RP with precipitates: a 200 um CdTe wafer, quenched from
% equilibrium at 1173 K (Te-rich), annealed at 900 K for 1000 s with
% 1e12 cm^-3 seed Te precipitates of ~1000 atoms.  Near the surfaces Te_i
% escape and the precipitates dissolve (a denuded zone); in the interior
% the precipitates take up the excess Te_i.  Placeholder CdTe
% parameters; about 10 min in Octave.
% Expected: precipitates dissolved within ~10 um of the surface (a denuded
% zone), coarsened but kept in the interior.

clear
clc
[conditions, defects, rxns, ppts] = ex_CdTe_setup(false);
D3RP_Set_Ga2O3_Geometry_BC_Solver
conditions.thickness_um = 200;
conditions.mesh_h0_nm = 1;
conditions.mesh_ratio = 1.15;
conditions.mesh_hmax_um = 5;
conditions.symmetry_flag = 'On';
conditions.EFs_ref = 'bulk';
conditions.EFs_left_eV = 0;
conditions.EFs_right_eV = 0;
conditions.surface_growth_flag = 'Off';
conditions.t_out = logspace(-6, 3, 19);
conditions.solver.verbose = 0;
conditions.T_anneal = 900;
conditions.T_dep_matrix_mu_flag = 'Off';
conditions.P_units = 'atm';
conditions.P_tot = 1;
conditions.mu_O_fixed = 0;
conditions.mu_Ga2O3 = -10;
conditions.pO2_left = 1;
conditions.pO2_right = 1;
conditions.pO2_init = 1;
conditions.init_mode = 'fullquench';
conditions.T_init = 1173;
conditions.init_mu = [-0.9 0];
conditions.mu_surface_extra = [-0.9 0];
conditions.fixed_element_names = {};
conditions.fixed_element_concs = [];
ppts.N_explicit = 20;
ppts.N_max = 1e7;
ppts.bin_ratio = 1.5;
m0 = kinetic_network(defects, conditions, 900, rxns);
pz0 = ppt_setup(ppts, m0, defects);
seed = zeros(pz0.nz, 1);
k = find(pz0.cell_a <= 1000 & pz0.cell_b >= 1000);
seed(k) = 1e12;
conditions.ppt_init_cells = seed;
tic;
sol = D3RP_run_anneal(conditions, defects, rxns, ppts);
fprintf('1D CdTe at 900 K with Te precipitates: %.0f s, %d steps\n', toc, sol.nsteps);
P = sol.prof(end);
iTi = find(strcmp(m0.fam_names, 'Te_{I,split}'));
d = P.depth_um;
depth_list = [0 1 5 10 20 40 60 100];
for xq = depth_list
    [~, j] = min(abs(d - xq));
    fprintf('  depth %6.2f um: Te_i %.3e  precipitates %.3e cm^-3  <r> %.2f nm  Te in precipitates %.3e\n', d(j), P.Cfam(j, iTi), P.ppt_number(j), P.ppt_mean_radius_nm(j), P.ppt_units(j));
end
[~, js] = min(abs(d - 0));
[~, jc] = min(abs(d - 100));
ex_check('denuded: Te in ppt at the surface / at the centre', P.ppt_units(js)/P.ppt_units(jc), 1e-2);
ex_check('interior keeps precipitates: |ln(N_ppt(centre)/1e12)| < ln 10', abs(log(P.ppt_number(jc)/1e12)), log(10));
