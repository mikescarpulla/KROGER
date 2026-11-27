%% D3RP_Set_Ga2O3_Geometry_BC_Solver.m
% Wafer geometry, mesh, surface conditions, time span and solver controls.

% wafer thickness and mesh (refined geometrically at both surfaces)
conditions.thickness_um = 650;
conditions.mesh_h0_nm = 0.5;      % first spacing at each surface (resolve the Debye length)
conditions.mesh_ratio = 1.08;     % geometric growth of the spacing
conditions.mesh_hmax_um = 5;      % largest spacing in the wafer interior

% use the mirror symmetry of the wafer when both faces see the same ambient
% ('Auto'), always ('On') or never ('Off').  Without symmetry the potential
% difference between the faces floats so that the total current is zero.
conditions.symmetry_flag = 'Auto';

% pinned surface Fermi level at each face
%   EFs_ref = 'Ec'  : value is Ec - EF at the surface (eV)
%   EFs_ref = 'Ev'  : value is EF - Ev at the surface (eV)
%   EFs_ref = 'bulk': surface EF equal to the initial bulk EF (flat bands)
conditions.EFs_ref = 'Ec';
conditions.EFs_left_eV = 1.0;
conditions.EFs_right_eV = 1.0;

% exchange of mobile native defects with the ambient at the surfaces
%   'Dirichlet' : surface held at equilibrium with the ambient (fast surface)
%   'Robin'     : flux out = v*(c - c_eq) with v = surface_velocity_cm_s
conditions.surface_exchange_flag = 'Dirichlet';
conditions.surface_velocity_cm_s = 1;

% Ga conservation: Ga atoms that leave the crystal through a surface (e.g. by
% injecting Ga vacancies) react with O2 there to form new Ga2O3, so the
% surface advances by (Ga atoms per cm2)/n_Ga; Ga entering the crystal
% consumes the surface.  'On' = move the surface by adding/removing surface
% nodes of size mesh_h0_nm; 'Off' = keep the surface fixed and only report
% the growth (both conserve Ga in the bookkeeping)
conditions.surface_growth_flag = 'On';

% times (s) at which the solution is stored; the last one is the anneal time
conditions.t_out = logspace(-9, log10(3600), 50);

% time integration and Newton controls
conditions.solver.dt0 = 1e-13;          % first time step (s)
conditions.solver.dt_min = 1e-20;
conditions.solver.dt_max = Inf;
conditions.solver.dt_growth_max = 2;
conditions.solver.bdf_order = 2;
conditions.solver.rtol = 0.02;          % local error tolerance on ln(c) and psi/kBT
conditions.solver.atol_conc = 1e8;      % concentrations below this do not control the step (cm^-3)
conditions.solver.newton_maxit = 30;      % chord-Newton iterations allowed per step
conditions.solver.chord_rate = 0.3;       % refresh the Jacobian if an iteration contracts less than this
conditions.solver.jac_reuse_ratio = 3;    % reuse the previous step's LU if a0/dt changed by less than this factor
conditions.solver.jac_reuse_maxit = 6;    % ... and the previous step converged within this many iterations
conditions.solver.newton_tol = 1e-8;      % on weighted updates of ln(c) (tight -> exact conservation)
conditions.solver.newton_tol_phi = 1e-6;  % on updates of psi/kBT
conditions.solver.newton_floor = 1e-5;    % accept when a fresh-Jacobian update stalls below this (roundoff floor)
conditions.solver.newton_slow = 15;       % do not grow dt after a step that needed more iterations than this
conditions.solver.du_limit = 5;         % max change of ln(c) per Newton update
conditions.solver.dphi_limit = 20;      % max change of psi/kBT per Newton update
conditions.solver.c_shift = 1;         % c0 in the variables w = ln(c + c0) (cm^-3)
conditions.solver.u_max = log(1e26);
conditions.solver.conservation_fixer = 'On'; % keep exact totals of elements that cannot leave (Sn)
conditions.solver.verbose = 1;
