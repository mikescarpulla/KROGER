function D3RP_sol = D3RP1D(conditions, defects, rxns, precips)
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
T = conditions.T_anneal;
isAnisotropic = isfield(conditions, 'diffusion_anisotropy_flag') && strcmp(conditions.diffusion_anisotropy_flag, 'On');
noDepth = ~isfield(conditions, 'depth_direction') || isempty(conditions.depth_direction);
if isAnisotropic && noDepth
    error('KROGER.D3RP1D: diffusion_anisotropy_flag = ''On'' needs conditions.depth_direction, the crystallographic direction of the depth (e.g. ''(001)'', ''(-201)'' or ''[010]'')')
end
model = kinetic_network(defects, conditions, T, rxns);
rc = model.rxn_counts;
fprintf('KROGER.D3RP1D model at %.1f K: %d species, %d reactions (rxns database: %d closed, %d frozen, %d zero rate, %d with species not simulated)\n', T, model.Ns, model.R, rc.closed, rc.frozen, rc.zero_rate, rc.not_simulated);
D3RP_report_diffusion(model, defects, conditions, T);

[cbulk, E_ref, c_init_T_init] = D3RP_initial_bulk(model, conditions, defects, rxns, T, conditions.init_mode);
fprintf('Initial bulk: EF = %.4f eV (Ec - EF = %.4f eV), n = %.3e cm-3\n', E_ref, model.bands.Ec - E_ref, cbulk(model.ie));

% precipitates: immobile pseudo-species appended to the species list
hasPrecips = nargin > 3 && ~isempty(precips);
z0 = zeros(0, 1);
if hasPrecips
    precips_cells = precips_setup(precips, model, defects);
    precips_data = precips_at_T(precips_cells, precips, model, conditions, T);
    model = precips_attach(model, precips_cells, precips_data);
    z0 = zeros(numel(model.precips_index), 1);
    hasInit = isfield(conditions, 'precips_init_cells');
    if hasInit
        hasInit = ~isempty(conditions.precips_init_cells);
    end
    if hasInit
        z0 = conditions.precips_init_cells(:);
    end
    cbulk = [cbulk; z0];
    fprintf('Precipitates: %d size cells per node (%s)\n', numel(z0), strjoin({precips_cells.name}, ', '));
end

% symmetry of the two faces
isOn = strcmp(conditions.symmetry_flag, 'On');
isAuto = strcmp(conditions.symmetry_flag, 'Auto');
sameFaces = isequal(conditions.ambient_left, conditions.ambient_right) && (conditions.EFs_left_eV == conditions.EFs_right_eV);
symmetric = isOn || (isAuto && sameFaces);
mesh = D3RP_mesh(conditions, symmetric);
fprintf('Mesh: %d nodes, symmetric half-wafer = %d, floating-potential unknown = %d\n', mesh.J, symmetric, ~symmetric);

bcL = D3RP_surface_bc(model, conditions, defects, 'left', E_ref);
if symmetric
    bcR = bcL;
else
    bcR = D3RP_surface_bc(model, conditions, defects, 'right', E_ref);
end
[Y0, info0] = D3RP_initial_profile(model, conditions, mesh, cbulk, E_ref, bcL, bcR);
if hasPrecips
    Y0(1 + model.precips_index, :) = repmat(log(z0 + conditions.solver.c_shift), 1, mesh.J);
end
fprintf('Initial band bending solved (%d Newton iterations); surface psi = %.3f V\n', info0.qe_iterations, Y0(1, 1)*conditions.kB*T);

sol = D3RP_transient(model, conditions, defects, mesh, bcL, bcR, Y0);
D3RP_sol = D3RP_postprocess(sol, model, conditions, defects);

% initial state and surface conditions (computed results, stored once here)
D3RP_sol.E_ref = E_ref;
D3RP_sol.c_bulk_init = cbulk;
D3RP_sol.c_bulk_T_init = c_init_T_init;
D3RP_sol.symmetric = symmetric;
D3RP_sol.EFs_left = bcL.EFs;
D3RP_sol.EFs_right = bcR.EFs;
D3RP_sol.mu_surface_left = bcL.mu;
D3RP_sol.mu_surface_right = bcR.mu;
% solver statistics
D3RP_sol.nsteps = sol.nsteps;
D3RP_sol.nrejected = sol.nrejected;
D3RP_sol.nfailed = sol.nfailed;
D3RP_sol.full_newton_retries = sol.full_newton_retries;
D3RP_sol.n_positivity_retries = sol.n_positivity_retries;
D3RP_sol.n_factorizations = sol.n_factorizations;
D3RP_sol.nodes_inserted = sol.nodes_inserted;
D3RP_sol.nodes_removed = sol.nodes_removed;
D3RP_sol.step_stats = sol.step_stats;
D3RP_sol.wall_time = sol.wall_time;
fprintf('Done: %d steps (%d rejected, %d Newton failures, %d full-Newton retries), %.1f s\n', sol.nsteps, sol.nrejected, sol.nfailed, sol.full_newton_retries, sol.wall_time);
hasGrowthEl = isfield(conditions, 'growth_element') && ~isempty(conditions.growth_element);
if hasGrowthEl
    fprintf('Front surface advanced %.3f nm (%s conservation)\n', D3RP_sol.growth_L_nm(end), conditions.growth_element);
end
for k = 1:numel(conditions.fixed_element_names)
    kel = find(strcmp(defects.element_names, conditions.fixed_element_names{k}));
    N_el = D3RP_sol.element_totals(kel, :);
    fprintf('%s conserved to %.2e (relative)\n', conditions.fixed_element_names{k}, abs(N_el(end)/N_el(1) - 1));
end
end

