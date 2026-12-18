function D3RP_sol = D3RP1D(conditions, defects, rxns, precips, run_options)
% KROGER.D3RP1D - defect drift-diffusion-reaction-Poisson in 1D.  Runs one
% isothermal anneal of a wafer:
%   1) builds the model (species + reaction network from rxns) at T_anneal;
%      the depth coordinate is along conditions.depth_direction (Miller
%      notation, '(001)', '(-201)', '[010]'), which sets the diffusivities of
%      the fluxes when conditions.diffusion_anisotropy_flag = 'On'
%      (core/diffusion_coefficients.m)
%   2) sets the initial bulk state (conditions.init_mode):
%        'equilibrium' : full equilibrium at T_anneal and ambient_init
%        'fullquench'  : full equilibrium at T_init and ambient_init (e.g. growth),
%                        defect family totals frozen, chargestates/carriers
%                        re-equilibrated at T_anneal (KROGER full quench)
%        'user'        : family totals from conditions.init_user_C (Ns x J)
%                        on the mesh, plus conditions.init_user_cbulk (Ns x 1)
%                        for the reference Fermi level
%   3) meshes the wafer, sets the surface conditions and the initial
%      quasi-equilibrium band bending
%   4) integrates in time and post-processes
% precips (optional): precipitate definitions (core/precips_new.m).  Their size
% distributions are solved at every node (core/precips_rates.m); initial cell
% populations from conditions.precips_init_cells (nz x 1, uniform; default 0).
% Optional conditions:
%   site_exclusion_site_types  limits the occupancy of those site types to
%                    conditions.num_sites (lattice-gas statistics,
%                    D3RP_site_exclusion_setup.m)
%   EFs_ref          one reference for both surfaces or a {left, right} pair
%   carrier_surface_velocity_left_cm_s / _right_cm_s  finite surface
%                    recombination velocities of the carriers
%   frozen_species_names  species held in place (no transport)
%   light_*          pair generation through one face (D3RP_light_settings.m);
%                    the floating wafer then develops its photovoltage
% The result also holds the currents of every species (D3RP_postprocess.m).
% With an applied bias, see KROGER.D3RP1D_TD.
% run_options (optional struct, may be []): how the run treats the pre-run
% problem check (D3RP_problem_check.m), which runs first:
%   accept_warnings  go on after warnings without asking (default false)
%   check_problem    run the check (default true)
%   ask              function handle replacing input() (tests)
% Errors of the check stop the run with every problem listed; warnings are
% printed and the user is asked whether to go on (D3RP_problem_check_decide.m).
%
% The inputs conditions, defects and rxns are not modified and are not
% copied into the result.  D3RP_sol holds computed results only;
% save it together with conditions, defects and rxns (as the master script
% does) to keep a complete record of a run.
% The helper functions (D3RP_*.m) are in the D3RP folder of the repository,
% which is put on the path if it is not there.
if exist('D3RP_transient', 'file') ~= 2
    addpath(fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'D3RP'));
end
if nargin < 4
    precips = [];
end
if nargin < 5 || isempty(run_options)
    run_options = struct();
end
% layers that name their own databases (D3RP_layer_database_resolve.m)
[defects, rxns, layer_databases] = D3RP_layer_database_resolve(conditions, defects, rxns);
checksProblem = ~isfield(run_options, 'check_problem') || run_options.check_problem;
if checksProblem
    report = D3RP_problem_check(conditions, defects, rxns, 'D3RP1D');
    D3RP_problem_check_decide(report, 'D3RP1D', run_options);
end
setup = D3RP_build_model(conditions, defects, rxns, precips, layer_databases);
model = setup.model;
T = conditions.T_anneal;

% symmetry of the two faces
isOn = strcmp(conditions.symmetry_flag, 'On');
isAuto = strcmp(conditions.symmetry_flag, 'Auto');
sameReference = strcmp(D3RP_surface_EF_reference(conditions, 'left'), D3RP_surface_EF_reference(conditions, 'right'));
sameFaces = isequal(conditions.ambient_left, conditions.ambient_right) && (conditions.EFs_left_eV == conditions.EFs_right_eV) && sameReference && ~D3RP_has_light(conditions);
symmetric = isOn || (isAuto && sameFaces);
% layered wafer (conditions.layers): both faces, no surface growth
layers = D3RP_layers(conditions);
hasLayers = ~isempty(layers);
if hasLayers
    growthOn = isfield(conditions, 'surface_growth_flag') && strcmp(conditions.surface_growth_flag, 'On');
    if isOn || growthOn
        error('KROGER.D3RP1D: a layered wafer (conditions.layers) needs symmetry_flag Off or Auto and surface_growth_flag Off')
    end
    symmetric = false;
end
mesh = D3RP_mesh(conditions, symmetric);
fprintf('Mesh: %d nodes, symmetric half-wafer = %d, floating-potential unknown = %d\n', mesh.J, symmetric, ~symmetric);
% position-dependent bands of a layered wafer on this mesh (D3RP_band_profile.m)
model = D3RP_attach_band_profile(model, conditions, mesh);
setup.model = model;

% bulk Fermi level at each face (an ohmic face is held at it): that of the
% layer at the face of a layered wafer, E_ref otherwise
EF_left = setup.E_ref;
EF_right = setup.E_ref;
if hasLayers
    EF_left = setup.layer_bulk.EF(1);
    EF_right = setup.layer_bulk.EF(end);
end
bcL = D3RP_contact_surface_bc(model, conditions, defects, 'left', setup.E_ref, EF_left);
if symmetric
    bcR = bcL;
else
    bcR = D3RP_contact_surface_bc(model, conditions, defects, 'right', setup.E_ref, EF_right);
end
[Y0, info0] = D3RP_initial_profile(model, conditions, mesh, setup.cbulk, setup.E_ref, bcL, bcR, setup.layer_bulk);
if setup.has_precips
    Y0(1 + model.precips_index, :) = repmat(log(setup.z0 + conditions.solver.c_shift), 1, mesh.J);
end
fprintf('Initial band bending solved (%d Newton iterations); surface psi = %.3f V\n', info0.qe_iterations, Y0(1, 1)*conditions.kB*T);

drives = struct('bias', [], 'light', [], 'vR0', 0);
if D3RP_has_light(conditions)
    if symmetric
        error('KROGER.D3RP1D: light enters through one face; use symmetry_flag Off or Auto')
    end
    drives.light = D3RP_light_settings(conditions);
end
sol = D3RP_transient_frozen_defects(model, conditions, defects, mesh, bcL, bcR, Y0, drives);
D3RP_sol = D3RP_postprocess(sol, model, conditions, defects);
D3RP_sol = D3RP_finish_result(D3RP_sol, sol, conditions, defects, setup, symmetric, bcL, bcR);
end
