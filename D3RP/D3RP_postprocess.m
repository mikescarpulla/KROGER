function out = D3RP_postprocess(sol, model, conditions, defects)
% Derived quantities at every output time k (the mesh can change in time
% because the surfaces grow, so profiles are stored per output time in
% out.prof(k)):
%   prof(k).x_um      material coordinate (um); the original front surface is 0
%   prof(k).depth_um  depth below the current front surface (um)
%   prof(k).C         J x Ns concentrations (cm^-3)
%   prof(k).psi       electrostatic potential (V)
%   prof(k).EC, EV    local band edges (eV, KROGER scale: EC = Ec(T) - psi)
%   prof(k).EFn, EFp  quasi-Fermi levels (eV) of the first band electron and
%                     the first band hole in conditions.carrier_names
%   prof(k).EF_carriers  J x K quasi-Fermi level of every electronic carrier
%   prof(k).Cfam      J x nfam total concentration of each defect family
%   prof(k).mu        J x num_elements local element chemical potentials (eV)
%                     backed out from the single-element native defects of
%                     each element (vacancies, interstitials: concentration-
%                     weighted averages of mu_el = (eta_i + q_i*EFn)/dm_i);
%                     NaN for elements without such defects
%   prof(k).precips_number, precips_units, precips_mean_radius_nm
%                     J x num_types, with precipitates
%   prof(k).x_face_um, J_species ((J-1) x Ns, conduction current e*q_i*Flux_i
%                     of every species, A/cm^2 along +x), J_displacement,
%                     J_total, flux ((J-1) x Ns particle fluxes, cm^-2 s^-1)
%                     at the faces between the nodes (BDF formula of the
%                     accepted step; NaN at t = 0 and after a mesh change)
%   prof(k).J_tunneling  with conditions.schottky_tunneling_feedback: the
%                     current of the tunneled electrons at the faces (A/cm^2,
%                     along +x), part of J_total
%   prof(k).J_trap_tunneling  with conditions.schottky_trap_tunneling_reactions:
%                     the current of the electrons from the metal into the
%                     traps at the faces (A/cm^2, along +x), part of J_total
% Labels: names (columns of prof.C), fam_names (columns of prof.Cfam);
% with precipitates also precips_index (columns of prof.C holding the size
% cells) and precips_size_grid (core/precips_size_grid.m) for size
% distributions (core/precips_size_distribution.m).
% Time series (1 x nt unless noted):
%   areal_fam (nfam x nt) depth-integrated family totals over the simulated
%                     domain (cm^-2; the half wafer when symmetric)
%   Q_bulk, sigma_L, sigma_R, Q_total  space charge, surface charges and
%                     total charge (C/cm^2; Q_total ~ 0 for a neutral wafer)
%   element_totals    num_elements x nt atoms of each element in the domain
%                     relative to the perfect host (cm^-2; e.g. a dopant)
%   growth_L_nm, growth_R_nm  surface advance from the conservation of
%                     conditions.growth_element (nm; 0 without one)
%   growth_to_surface atoms of the growth element delivered to each surface
%                     (cm^-2, 2 x nt)
%   growth_balance_error  [delivered to surfaces] - [removed from crystal]
%                     (cm^-2; checks the conservation of the discretization)
%   currents          one entry per accepted time step: t, V_applied (NaN
%                     without bias), V_device (= vR, left contact relative to
%                     the right one), J_total (mean over the faces),
%                     continuity_error (largest deviation of the total current
%                     between faces / the larger of the largest one-way
%                     drift-diffusion charge flux or displacement current at
%                     a face and the displacement current that the Newton
%                     tolerance on the potential allows,
%                     eps*kBT/q*newton_tol_phi/(thickness*dt)),
%                     J_displacement_left/right, J_species_left/right (steps
%                     x Ns), flux_left/right (particle fluxes, the only record
%                     of neutral species) at the first and last face, and
%                     transferred_left/right (cm^-2, steps x Ns): particles
%                     carried through those faces since t = 0, integrated
%                     with the BDF formula of the steps (they balance the
%                     content changes to round-off), and
%                     gross_current_left/right (A/cm2): the one-way
%                     drift-diffusion charge current plus the size of the
%                     displacement and tunneled currents at the first and
%                     last face, the scale of the round-off of the currents
%                     there
kT = conditions.kB*conditions.T_anneal;
b = model.bands;
Ns = model.Ns;
nv = Ns + 1;
nt = numel(sol.t);
nfam = numel(model.fam_names);
nel = defects.num_elements;
nat = cell(1, nel);
for iel = 1:nel
    nat{iel} = local_native(model, iel);
end
% permittivity of every face and bands, levels and densities of states of
% every node (the layers' own with position-dependent bands, D3RP_band_profile.m)
epsS = D3RP_face_permittivity(model, conditions, sol.mesh_final.J - 1)*conditions.eps0;
[Ec_nodes, Ev_nodes] = D3RP_node_bands(model);
carrier_levels = D3RP_node_carrier_energies(model);
lnN_nodes = D3RP_node_lnN(model, 1:model.Ns);
g_nodes = model.g(:);
if isfield(model, 'band_profile') && ~isempty(model.band_profile)
    g_nodes = g_nodes + model.band_profile.shift_g;
end
e = conditions.q;
c0 = conditions.solver.c_shift;
ie = model.ie;
ih = model.ih;
icar = model.icar;
hasRight = ~sol.mesh_final.symmetric;
hasSiteExclusion = isfield(model, 'site_exclusion') && ~isempty(model.site_exclusion);
% fixed doping of a layered wafer (conditions.layers, D3RP_layers.m)
layers = D3RP_layers(conditions);
hasLayers = ~isempty(layers);
out.t = sol.t;
% labels of the columns of prof(k).C and prof(k).Cfam (species and defect
% families of the model, which can differ from the database: kinetic_defect_list)
out.names = model.names;
out.fam_names = model.fam_names;
if isfield(model, 'precips_index')
    % precipitate size cells: the cell populations at node j are
    % prof(k).C(j, precips_index(size_grid(p).variable_index))
    out.precips_index = model.precips_index;
    out.precips_size_grid = precips_size_grid(model.precips_cells, [model.precips_data.r1]);
end
out.areal_fam = zeros(nfam, nt);
out.Q_bulk = zeros(1, nt);
out.sigma_L = zeros(1, nt);
out.sigma_R = zeros(1, nt);
out.Q_total = zeros(1, nt);
out.element_totals = zeros(nel, nt);
out.vR = zeros(1, nt);
% tunneling feedback: every profile gets J_tunneling (NaN where the faces have
% no step, as J_species)
hasTunnelingFaces = any(cellfun(@(faces) isfield(faces, 'J_tunneling'), sol.J_faces));
hasTrapFaces = any(cellfun(@(faces) isfield(faces, 'J_trap_tunneling'), sol.J_faces));
for k = 1:nt
    x = sol.Xc{k};
    J = numel(x);
    hh = diff(x);
    V = zeros(1, J);
    V(1:end-1) = V(1:end-1) + hh/2;
    V(2:end) = V(2:end) + hh/2;
    Y = reshape(sol.Yc{k}(1:nv*J), nv, J);
    phi = Y(1, :);
    c = max(exp(Y(2:end, :)) - c0, 0);
    u = log(max(c, 1e-300));
    psi = phi*kT;
    % quasi-Fermi level of every electronic carrier (local level E_k - psi)
    xc = u(icar, :) - lnN_nodes(icar, :);
    [dc_, ~] = carrier_degeneracy(xc, model.car_is_band, model.car_degen, conditions);
    EFcar = (carrier_levels - psi) + model.car_sgn.*(kT*(xc + dc_));
    EFn = EFcar(ie, :);
    EFp = EFcar(ih, :);
    Cfam = zeros(J, nfam);
    for f = 1:nfam
        Cfam(:, f) = sum(c(model.fam_members{f}, :), 1)';
        out.areal_fam(f, k) = sum(Cfam(:, f)'.*V);
    end
    eta = g_nodes + kT*(u - lnN_nodes) + model.q*psi;
    if hasSiteExclusion
        species = model.site_exclusion.species;
        gamma = D3RP_site_exclusion_excess(model.site_exclusion, c);
        eta(species, :) = eta(species, :) + kT*gamma(species, :);
    end
    eta(ie, :) = EFn;
    P.x_um = x'*1e4;
    P.depth_um = (x' - x(1))*1e4;
    P.C = c';
    P.psi = psi';
    P.EC = (Ec_nodes - psi)';
    P.EV = (Ev_nodes - psi)';
    P.EFn = EFn';
    P.EFp = EFp';
    P.EF_carriers = EFcar';
    P.Cfam = Cfam;
    P.mu = zeros(J, nel);
    for iel = 1:nel
        P.mu(:, iel) = local_mu(eta, c, nat{iel}, model, iel, EFn)';
    end
    hasPrecips = isfield(model, 'precips_index');
    if hasPrecips
        % precipitates of each type: number density, units held, mean radius
        np = numel(model.precips_cells);
        P.precips_number = zeros(J, np);
        P.precips_units = zeros(J, np);
        P.precips_mean_radius_nm = zeros(J, np);
        for p = 1:np
            ipp = model.precips_index(model.precips_cells(p).off + (1:model.precips_cells(p).nz));
            P.precips_number(:, p) = sum(c(ipp, :), 1)';
            P.precips_units(:, p) = (model.precips_cells(p).units'*c(ipp, :))';
            nbar = P.precips_units(:, p)./max(P.precips_number(:, p), 1e-300);
            P.precips_mean_radius_nm(:, p) = 1e7*model.precips_data(p).r1*nbar.^(1/3);
        end
    end
    % current densities (A/cm^2, along +x) at the faces between the nodes
    P.x_face_um = 0.5*(P.x_um(2:end) + P.x_um(1:end-1));
    faces = sol.J_faces{k};
    P.J_species = faces.J_species';
    P.J_displacement = faces.J_displacement';
    P.J_total = sum(P.J_species, 2) + P.J_displacement;
    if hasTunnelingFaces
        P.J_tunneling = NaN(numel(P.J_displacement), 1);
        if isfield(faces, 'J_tunneling')
            P.J_tunneling = faces.J_tunneling(:);
        end
        P.J_total = P.J_total + P.J_tunneling;
    end
    if hasTrapFaces
        % trap-assisted tunneling: the electrons from the metal into the traps
        P.J_trap_tunneling = NaN(numel(P.J_displacement), 1);
        if isfield(faces, 'J_trap_tunneling')
            P.J_trap_tunneling = faces.J_trap_tunneling(:);
        end
        P.J_total = P.J_total + P.J_trap_tunneling;
    end
    P.flux = faces.flux';
    out.prof(k) = P;
    rho = model.q'*c;
    if hasLayers
        nodes = D3RP_layer_nodes(layers, x);
        rho = rho + nodes.fixed_charge;
    end
    out.Q_bulk(k) = e*sum(rho.*V);
    % charge held in the surface states (Gauss's law with zero field outside)
    out.sigma_L(k) = -epsS(1)*(psi(2) - psi(1))/hh(1) - e*V(1)*rho(1);
    if hasRight
        out.sigma_R(k) = epsS(end)*(psi(J) - psi(J-1))/hh(J-1) - e*V(J)*rho(J);
    end
    out.Q_total(k) = out.Q_bulk(k) + out.sigma_L(k) + out.sigma_R(k);
    out.element_totals(:, k) = (model.dm'*c)*V';
    if hasRight
        out.vR(k) = sol.Yc{k}(end)*kT;
    end
end
out.currents = sol.currents;
out.growth_L_nm = 1e7*sol.surface_growth_cm(1, :);
out.growth_R_nm = 1e7*sol.surface_growth_cm(2, :);
out.growth_to_surface = sol.G_to_surface_cm2;
out.growth_balance_error = sum(sol.G_to_surface_cm2, 1) + (sol.G_deficit_cm2 - sol.G_deficit_cm2(1));
end


function idx = local_native(model, iel)
idx = [];
for i = 1:model.Ns
    row = model.dm(i, :);
    nz = find(row ~= 0);
    isSingle = (numel(nz) == 1) && (model.carrier(i) == 0) && (model.code(i) > 0);
    if isSingle
        isEl = nz == iel;
        if isEl
            idx(end+1) = i;
        end
    end
end
end


function mu = local_mu(eta, c, idx, model, iel, EFn)
noIdx = isempty(idx);
if noIdx
    mu = NaN(1, size(c, 2));
    return
end
est = (eta(idx, :) + model.q(idx).*EFn)./model.dm(idx, iel);
w = c(idx, :);
mu = sum(est.*w, 1)./sum(w, 1);
end
