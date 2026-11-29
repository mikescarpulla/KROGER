%% D3RP_Ga2O3_Set_Geometry_BC.m
% Wafer geometry, mesh, surface conditions and output times for the
% beta-Ga2O3 anneal.  The numerical solver controls are set by
% D3RP_Set_Solver_Defaults.

% crystallographic direction of the depth coordinate (the diffusion
% direction), in Miller notation (core/crystal_direction_vector.m):
%   '(hkl)' normal to a wafer cut on (hkl): '(001)', '(-201)', '(010)'
%   '[uvw]' a lattice direction: '[010]' (= the (010) normal, along b)
% Used with diffusion_anisotropy_flag = 'On' (D3RP_Ga2O3_Set_Kinetic_Conditions).
conditions.depth_direction = '(001)';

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
conditions.growth_element = 'Ga';
conditions.growth_element_sites = [1 2];   % Ga sublattices in num_sites: n_Ga = sum of these

% times (s) at which the solution is stored; the last one is the anneal time
conditions.t_out = logspace(-9, log10(3600), 50);
