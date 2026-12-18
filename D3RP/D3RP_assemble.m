function [F, Jm, aux] = D3RP_assemble(y, model, conditions, mesh, bcL, bcR, ts, needJac)
% Residual F(y) and Jacobian dF/dy of the fully coupled, implicitly
% time-discretized drift-diffusion-reaction-Poisson system.
%
% Unknowns (node-major ordering, nv = Ns+1 per node):
%   Y(1,j)   = phi_j = psi_j/kBT
%   Y(1+i,j) = w_ij  = ln(c_ij + c0)   shifted-log concentration variable:
%              behaves as ln(c) for c >> c0 (positivity, 40 decades of
%              range) and linearly for c << c0, which keeps the Jacobian
%              well conditioned for negligible species.
%              c0 = conditions.solver.c_shift.
%   y(nv*J + u) = z_u = ln(n_u + c0), the sheet density (cm^-2) of every
%              charge state of the interface states
%              (conditions.interface_defects, D3RP_interface_states_build.m),
%              when there are any
%   y(end)   = vR (full wafer, ~mesh.symmetric): offset of the electron
%              electrochemical potential at x = L relative to x = 0 (in kBT)
%
% Species i at node j (finite volume of width V_j):
%   V_j*(a0*c_ij + H_ij)/dt + Flux_i(j+1/2) - Flux_i(j-1/2) - V_j*R_ij = 0
% Scharfetter-Gummel flux, driven by the electrochemical potential gradient
% (chemical potential + chargestate x electrostatic potential):
%   Flux = (D/h)*[B(dW)*c_j - B(-dW)*c_j+1],  dW = q*(phi_j+1-phi_j) + (delta_j+1 - delta_j)
% (+ s_j+1 - s_j with position-dependent bands, D3RP_band_profile.m: s also
% enters the backward rate of every reaction, and eps the face's own)
% (delta: degeneracy correction of the electronic carriers, site-exclusion
% excess of the species on limited site types, D3RP_site_exclusion_setup.m)
% with D = model.D_depth, the diffusivity along the depth direction of the
% wafer (conditions.depth_direction, core/diffusion_coefficients.m), times
% mu(E)/mu0 for a carrier with a saturation velocity
% (D3RP_velocity_saturation_inputs.m); zero on a face that touches a node of
% an insulator layer, whose species rows hold c = 0 (D3RP_insulator_nodes.m).
% Robin contacts: flux v*(c - c_s) into the contact, v raised by the
% image-force lowering at a thermionic contact (D3RP_thermionic_contact_setup.m).
% Mediated diffusion: D of a mediated species at face j+1/2 is
%   D*(a_j + a_j+1)/2, a = model.med.A*c (mediator activity)
% Poisson:  -(eps/h)(psi_j+1-psi_j) + (eps/h)(psi_j-psi_j-1) - e*V_j*sum_i q_i c_ij = 0
% Floating wafer (no external circuit): total current at the face between
% nodes 1 and 2 (= everywhere in 1D) is zero:
%   e*sum_i q_i*Flux_i(3/2) + d/dt[eps*E(3/2)] = 0
% With an applied bias (ts.bias, KROGER.D3RP1D_TD) that row is the external
% circuit instead: vR = (V - R_s*J_total)/kBT, J_total = the same total
% current density.  Light (ts.generation, 1 x J pairs per control volume per
% second, D3RP_light_cell_generation.m) is a source of the band electron and
% hole (ts.generation_species).  Defects made during a stage
% (ts.defect_source, Ns x J particles per control volume per second,
% D3RP_defect_generation_source.m) are a source of their species.
% Tunneling feedback (ts.tunneling, conditions.schottky_tunneling_feedback,
% D3RP_schottky_tunneling_source.m): one entry per Schottky barrier
% (D3RP_barrier_make.m: the electrons or holes at the left or right contact,
% conditions.schottky_barriers, default the left electrons); the carriers
% that tunnel through a barrier are a generation term of the carrier's
% balance at their exit points, computed in the barrier's frame from the
% barrier and the carrier's quasi-Fermi level of the current iterate; their
% charge current across the first face is part of the total current, and the
% Jacobian holds the dense block of the nodes within the tunneling depth
% (and, at the right contact, the column of vR, which moves the metal Fermi
% level).
% Interface states (ts.interface, D3RP_interface_states_build.m): their rate
% rows (a0*n + H)/dt - production follow the node rows; their captures are
% losses of the carriers at their node, and their charge is a sheet charge in
% the Poisson row of their node.  With an interfacial layer at the left
% contact the first Poisson row is Gauss's law across the layer,
% ... + (eps_i*kBT/delta)*(phi_1 - phi_metal) = 0, phi_1 is solved and the
% contact species' surface densities follow phi_1.
% Trap-assisted tunneling (ts.trap_tunneling: one entry per barrier with
% metal_EF_eV and setup, conditions.schottky_trap_tunneling_*,
% D3RP_trap_tunneling_terms.m): traps within the depth exchange carriers with
% the metal at rate R (metal -> trap), a loss of the empty trap and a gain of
% the filled one at their node; the carriers cross the faces between the
% contact and the node, so their charge current at the first face is part of
% the total current, and
% the Jacobian holds the dense block of the trap rows and the phi of the
% nodes within the depth.  Field enhancement (ts.field_enhancement,
% conditions.trap_field_enhancement_reactions, D3RP_field_enhancement_factor.m):
% the forward and backward rates of the chosen reactions times 1 + Gamma(F)
% at each node (Hurkx), with the derivatives through the field at the node.
% Poole-Frenkel lowering (conditions.trap_poole_frenkel_reactions): the
% emission (backward) rate also times exp(dE/kT), dE = sqrt(q|F|/(pi eps0
% eps_r)), and Gamma at the lowered depth when the reaction has both.
% Band-to-band tunneling (ts.band_to_band_tunneling,
% conditions.band_to_band_tunneling_*, D3RP_band_to_band_tunneling_setup.m):
% the local Hurkx rate U = A|F|^sigma exp(-F0/|F|)(np - ni^2)/((n + ni)(p + ni))
% removes (or, negative, makes) band electron-hole pairs at each node, with
% the derivatives through n, p and the field at the node.
%
% Free surface Fermi level (conditions.EFs_ref = 'equilibrium', bcL.EF_free,
% symmetric half wafer): phi_1 is the unknown surface Fermi level, EFs =
% E_ref + kBT*phi_1 (gauge: the electron electrochemical potential at the
% surface is E_ref); the Dirichlet values at the first node follow it
% (D3RP_surface_concentrations.m), and the Poisson row of that node keeps zero
% field at the outer face (no surface charge), so the wafer stays neutral and,
% with the charge-conserving species balances, no net charge crosses the
% surface.
%
% ts : time-step struct with a0, dt, H (Ns x J history), HD (history of the
%      displacement field at the first face, floating case only); optional
%      ts.noscale = true returns the unscaled residual and Jacobian;
%      optional ts.bias (V_over_kT, R_over_kT), ts.generation and
%      ts.generation_species; optional ts.defect_source; optional ts.tunneling (a cell row, one struct
%      per barrier: barrier, metal_EF_eV, floor_eV);
%      optional ts.interface and ts.H_interface (interface states);
%      optional ts.trap_tunneling (a cell row, one struct per barrier:
%      setup, metal_EF_eV) and ts.field_enhancement.
Ns = model.Ns;
nv = Ns + 1;
J = mesh.J;
N = nv*J;
% interface states (conditions.interface_defects): their unknowns follow the
% node unknowns, before vR
hasInterface = isfield(ts, 'interface') && ~isempty(ts.interface);
interface = [];
nU = 0;
if hasInterface
    interface = ts.interface;
    nU = interface.n_unknowns;
end
N = N + nU;
interfacial = hasInterface && ~isempty(interface.layer);
% dipole sheet species at the left contact (D3RP_interface_reactions_build.m):
% the contact potential steps with their densities
dipolar = hasInterface && isfield(interface, 'faces') && ~isempty(interface.faces) && interface.faces.has_dipole;
floating = ~mesh.symmetric;
if floating
    N = N + 1;
end
isEFFree = isfield(bcL, 'EF_free') && bcL.EF_free;
if isEFFree && ~mesh.symmetric
    error('conditions.EFs_ref = ''equilibrium'' is implemented for the symmetric half wafer only')
end
c0 = conditions.solver.c_shift;
tiny = 1e-300;
Y = reshape(y(1:nv*J), nv, J);
phi = Y(1, :);
wv = Y(2:end, :);
dcdw = exp(wv);
c = max(dcdw - c0, 0);
lnc = log(max(c, tiny));
rho_c = dcdw./max(c, tiny);
icar = model.icar;
a0 = ts.a0;
dt = ts.dt;
h = mesh.h;
V = mesh.V;
e = conditions.q;
kT = conditions.kB*conditions.T_anneal;
% position-dependent bands of a layered wafer (D3RP_band_profile.m): the
% permittivity of every face and the shifts s of every species and node
band_shift = D3RP_node_shift(model, kT);
if isempty(band_shift)
    epsV = conditions.eps_r*conditions.eps0*kT;
    eps_first = epsV;
else
    epsV = D3RP_face_permittivity(model, conditions, J - 1)*conditions.eps0*kT;
    eps_first = epsV(1);
end
q = model.q;
if isEFFree
    EFsNow = bcL.E_ref + kT*phi(1);
    surfaceConcentrationsLeft = D3RP_surface_concentrations(model, conditions, bcL, EFsNow);
    % d ln(c_s + c0)/d phi_1 by a finite difference (carriers: Fermi-Dirac)
    dphiFiniteDifference = 1e-6;
    surfaceConcentrationsShifted = D3RP_surface_concentrations(model, conditions, bcL, EFsNow + kT*dphiFiniteDifference);
    dlncSurfaceDphi = (log(surfaceConcentrationsShifted + c0) - log(surfaceConcentrationsLeft + c0))/dphiFiniteDifference;
elseif interfacial || dipolar
    % interfacial layer at the left contact: phi_1 is solved and the surface
    % densities follow it (non-degenerate; also when dipoles step the contact
    % potential)
    surfaceConcentrationsLeft = bcL.c(:).*exp(-q(:)*(phi(1) - interface.phi_start));
    dcSurfaceDphi = -q(:).*surfaceConcentrationsLeft;
    dlncSurfaceDphi = dcSurfaceDphi./(surfaceConcentrationsLeft + c0);
else
    surfaceConcentrationsLeft = bcL.c;
end

%% degeneracy corrections of all electronic carriers (derivatives w.r.t. ln c):
%% Fermi-Dirac for band carriers, lattice gas for localized carriers
del = zeros(Ns, J);
ddel = zeros(Ns, J);
[del(icar, :), ddel(icar, :)] = carrier_degeneracy(lnc(icar, :) - D3RP_node_lnN(model, icar), model.car_is_band, model.car_degen, conditions);
%% site exclusion: excess chemical potential of the species on limited site
%% types (D3RP_site_exclusion_setup.m); its derivatives couple the species
%% that share a site, so they enter the Jacobian separately
hasSiteExclusion = isfield(model, 'site_exclusion') && ~isempty(model.site_exclusion);
if hasSiteExclusion
    siteExclusion = model.site_exclusion;
    [gamma, freeSites] = D3RP_site_exclusion_excess(siteExclusion, c);
    del(siteExclusion.species, :) = del(siteExclusion.species, :) + gamma(siteExclusion.species, :);
end

%% transport (Scharfetter-Gummel)
dphi = phi(2:J) - phi(1:J-1);
xarg = q*dphi + del(:, 2:J) - del(:, 1:J-1);
if ~isempty(band_shift)
    xarg = xarg + band_shift(:, 2:J) - band_shift(:, 1:J-1);
end
[Bp, dBp] = kinetic_bernoulli(xarg);
[Bm, dBm] = kinetic_bernoulli(-xarg);
% layer databases (D3RP_layer_database_resolve.m): each layer's diffusion
% coefficients, the species it does not have and the reactions it lists
database = [];
if isfield(model, 'band_profile') && ~isempty(model.band_profile) && isfield(model.band_profile, 'species_absent')
    database = model.band_profile;
end
hasDatabases = ~isempty(database);
if hasDatabases
    D_face = D3RP_layer_database_face_diffusion(database.D_depth_node);
    Dh = D_face.*repmat(1./h, Ns, 1);
else
    Dh = model.D_depth*(1./h);
end
med = model.med;
hasMed = med.n > 0;
if hasMed
    am = med.A*c;
    amf = 0.5*(am(:, 1:J-1) + am(:, 2:J));
    if hasDatabases
        Dh(med.sp, :) = (D_face(med.sp, :).*repmat(1./h, numel(med.sp), 1)).*amf;
    else
        Dh(med.sp, :) = (model.D_depth(med.sp)*(1./h)).*amf;
    end
end
% velocity saturation of the carriers (D3RP_velocity_saturation_inputs.m):
% the face diffusivity times mu(E)/mu0 with E the field at the face
saturation = D3RP_velocity_saturation_inputs(conditions, model);
if ~isempty(saturation)
    [mobilityFactor, dlnMobilityFactor] = D3RP_face_mobility_factor(saturation, dphi, h, kT);
    Dh(saturation.species, :) = Dh(saturation.species, :).*mobilityFactor;
end
% thermionic emission of the band carriers across an abrupt heterojunction
% (conditions.heterojunction_thermionic_flag, D3RP_band_profile.m): on the
% face across a layer interface the flux is v_R*[c_L*exp(-x) - c_R] when the
% right side is higher for the carrier and v_R*[c_L - c_R*exp(x)] otherwise
% (x: the driving force dW, v_R the Richardson velocity), which is zero at
% equal quasi-Fermi levels; written as Bp, Bm so that the Jacobian terms
% below are those of the Scharfetter-Gummel flux
% (or only across the boundaries of conditions.heterojunction_thermionic_boundaries,
% set by D3RP_interface_conditions.m for interfaces with thermionic transport)
thermionic_all = isfield(conditions, 'heterojunction_thermionic_flag') && strcmp(conditions.heterojunction_thermionic_flag, 'On');
thermionic_boundaries = [];
if isfield(conditions, 'heterojunction_thermionic_boundaries')
    thermionic_boundaries = conditions.heterojunction_thermionic_boundaries;
end
thermionic_on = ~isempty(band_shift) && (thermionic_all || isfield(conditions, 'heterojunction_thermionic_boundaries'));
faces = [];
if thermionic_on
    faces = model.band_profile.interface_faces;
    if ~thermionic_all
        chosen = ismember(model.band_profile.interface_face_boundaries, thermionic_boundaries(:)');
        faces = faces(chosen);
    end
end
if thermionic_on && ~isempty(faces)
    band_carriers = model.icar(model.car_is_band);
    lnN_nodes = D3RP_node_lnN(model, band_carriers);
    for m = 1:numel(band_carriers)
        i = band_carriers(m);
        x_face = xarg(i, faces);
        right_higher = x_face + (lnN_nodes(m, faces + 1) - lnN_nodes(m, faces)) >= 0;
        exp_x = exp(min(x_face, 690));
        exp_minus_x = exp(min(-x_face, 690));
        % sqrt(kT/(2 pi m)) from the thermal velocity sqrt(3 kT/m)
        velocity = model.vth(i)/sqrt(6*pi);
        Dh(i, faces) = velocity;
        Bp(i, faces) = right_higher.*exp_minus_x + ~right_higher;
        dBp(i, faces) = -right_higher.*exp_minus_x;
        Bm(i, faces) = right_higher + ~right_higher.*exp_x;
        dBm(i, faces) = -(~right_higher).*exp_x;
    end
    if ~isempty(saturation)
        on_carrier = ismember(saturation.species, band_carriers);
        dlnMobilityFactor(on_carrier, faces) = 0;
    end
end
% insulator layers (conditions.layers insulator_flag, D3RP_insulator_nodes.m):
% no species crosses a face that touches an insulator node
insulator = [];
if isfield(model, 'insulator')
    insulator = model.insulator;
end
hasInsulator = ~isempty(insulator);
if hasInsulator
    Dh(:, insulator.faces) = 0;
end
if hasDatabases
    % no species crosses a face that touches a node where it is absent
    absentFace = database.species_absent(:, 1:J-1) | database.species_absent(:, 2:J);
    Dh(absentFace) = 0;
end
if hasInterface && isfield(interface, 'faces') && ~isempty(interface.faces) && isfield(interface.faces, 'blocked_species') && ~isempty(interface.faces.blocked_species)
    % blocked species cross an interface between layers only by its
    % reactions (D3RP_interface_reactions_build.m)
    Dh(sub2ind(size(Dh), interface.faces.blocked_species, interface.faces.blocked_faces)) = 0;
end
cL = c(:, 1:J-1);
cR = c(:, 2:J);
Flux = Dh.*(Bp.*cL - Bm.*cR);
G = Dh.*(dBp.*cL + dBm.*cR);

%% reactions (mass action, shared with the 0D kinetic SQ: core/kinetic_reaction_rates.m)
rx = model.rx;
hasMedR = rx.nmed > 0;
[Ef, Eb, rate, Rp, gross, sR] = kinetic_reaction_rates(rx, c, lnc, del(icar, :));
if ~isempty(band_shift)
    % the backward (emission, generation) rates follow the local bands,
    % ln E_b + sum_i S_ir*s_i, so that detailed balance holds at every node
    Eb = Eb.*exp(rx.S'*band_shift);
    if hasDatabases
        % each reaction only where its layer's database lists it
        Ef = Ef.*database.rxn_active;
        Eb = Eb.*database.rxn_active;
    end
    rate = Ef - Eb;
    Rp = rx.S*rate;
    gross = rx.Sabs*(Ef + Eb);
end
% band-to-band tunneling (ts.band_to_band_tunneling,
% D3RP_band_to_band_tunneling_setup.m): net recombination U of the band
% electron and hole at each node, with ni^2 = E_b/k_f of their band_to_band
% reaction (k_f with its degeneracy correction)
hasBandToBandTunneling = isfield(ts, 'band_to_band_tunneling') && ~isempty(ts.band_to_band_tunneling);
if hasBandToBandTunneling
    btbt = ts.band_to_band_tunneling;
    lnKf = rx.lkf(btbt.reaction) - rx.Cb(btbt.reaction, :)*del(icar, :);
    btbtNi2 = Eb(btbt.reaction, :).*exp(-lnKf);
    [btbtU, btbtDn, btbtDp, btbtLeft, btbtRight, btbtDleft, btbtDright] = D3RP_band_to_band_tunneling_rate(btbt, phi, mesh.x, c, btbtNi2, kT);
end
% field dependence of chosen capture reactions: Hurkx (both directions
% times 1 + Gamma(F) at the node) and Poole-Frenkel (the emission also times
% exp(dE_PF/kT))
hasEnhancement = isfield(ts, 'field_enhancement') && ~isempty(ts.field_enhancement);
if hasEnhancement
    enhancement = ts.field_enhancement;
    [forwardFactor, dforwardDleft, dforwardDright, fieldLeft, fieldRight, backwardFactor, dbackwardDleft, dbackwardDright] = D3RP_field_enhancement_factor(enhancement, phi, mesh.x, conditions, D3RP_field_enhancement_depths(enhancement, model, kT));
    enhanced = enhancement.reactions;
    % the rates without the factors
    forwardPlain = Ef(enhanced, :);
    backwardPlain = Eb(enhanced, :);
    Ef(enhanced, :) = Ef(enhanced, :).*forwardFactor;
    Eb(enhanced, :) = Eb(enhanced, :).*backwardFactor;
    rate = Ef - Eb;
    Rp = rx.S*rate;
    gross = rx.Sabs*(Ef + Eb);
end

%% precipitates (core/precips_rates.m, model from core/precips_attach.m), node by node:
%% nucleation, growth and dissolution with the local monomers and carriers;
%% the sink strength of the Brailsford-Bullough factor is evaluated at the
%% current state (its derivative is left out of the Jacobian)
hasPrecips = isfield(model, 'precips_index');
pI = [];
pJ = [];
pV = [];
if hasPrecips
    ip = model.precips_index;
    Ns0 = model.Ns_network;
    k2o = 0;
    if isfield(conditions, 'precips_k2_other')
        k2o = conditions.precips_k2_other;
    end
    for j = 1:J
        zj = c(ip, j);
        kbb = precips_sink_strength(model.precips_cells, model.precips_data, zj, k2o);
        [Fc_p, Fz_p, Jcc_p, Jcz_p, Jzc_p, Jzz_p, ~, Gc_p, Gz_p] = precips_rates(model.precips_cells, model.precips_data, model, lnc(1:Ns0, j), del(icar, j), ddel(icar, j), zj, kbb, needJac);
        Rp(1:Ns0, j) = Rp(1:Ns0, j) + Fc_p;
        Rp(ip, j) = Rp(ip, j) + Fz_p;
        gross(1:Ns0, j) = gross(1:Ns0, j) + Gc_p;
        gross(ip, j) = gross(ip, j) + Gz_p;
        if needJac
            % d(Rp)/d(ln c) for network species, d(Rp)/d(c) for precipitate cells
            Bj = [Jcc_p, Jcz_p; Jzc_p, Jzz_p];
            [bi, bk, bv] = find(Bj);
            isZ = bk > Ns0;
            dlnc_dw = rho_c(bk, j);
            dlnc_dw(isZ) = dcdw(bk(isZ), j);
            pI = [pI; 1 + bi + nv*(j-1)];
            pJ = [pJ; 1 + bk + nv*(j-1)];
            pV = [pV; -bv.*V(j).*dlnc_dw];
        end
    end
end

%% species residuals
zc = zeros(Ns, 1);
Fs = (a0*c + ts.H).*V/dt + [Flux, zc] - [zc, Flux] - Rp.*V;
if hasBandToBandTunneling
    Fs(btbt.electron, :) = Fs(btbt.electron, :) + btbtU.*V;
    Fs(btbt.hole, :) = Fs(btbt.hole, :) + btbtU.*V;
end
% optical generation of electron-hole pairs, per control volume
hasGeneration = isfield(ts, 'generation');
if hasGeneration
    Fs(ts.generation_species, :) = Fs(ts.generation_species, :) - repmat(ts.generation, 2, 1);
end
% defects made during the stage (D3RP_defect_generation_source.m), per
% control volume
hasDefectSource = isfield(ts, 'defect_source');
if hasDefectSource
    Fs = Fs - ts.defect_source;
end
% tunneling through Schottky barriers (D3RP_barrier_make.m): the carriers
% that tunnel are generated at their exit points (ts.tunneling: one entry per
% barrier with its metal Fermi level and the step's energy floor)
vRNow = 0;
if floating
    vRNow = y(end);
end
tunnelingTerms = {};
if isfield(ts, 'tunneling')
    for t = 1:numel(ts.tunneling)
        entry = ts.tunneling{t};
        barrier = entry.barrier;
        carrierSpecies = barrier.species;
        order = D3RP_barrier_frame_nodes(barrier, J);
        [band, quasiFermi] = D3RP_barrier_frame_energies(barrier, model, phi, entry.metal_EF_eV, kT, vRNow, lnc, del);
        % far below the energy floor the backflow is nil; the quasi-Fermi
        % level is held there so that nodes nearly empty of carriers (ln c ->
        % -inf) give no huge derivatives through the exit-point interpolation
        quasiFermiLowest = entry.floor_eV - 40*kT;
        quasiFermiFree = (quasiFermi > quasiFermiLowest) & (c(carrierSpecies, order) > 1e-200);
        quasiFermi(~quasiFermiFree) = quasiFermiLowest;
        source = D3RP_schottky_tunneling_source(D3RP_barrier_frame_positions_nm(barrier, mesh.x), band, quasiFermi, conditions.T_anneal, conditions, entry.floor_eV, needJac, barrier.constants);
        nodes = order(1:source.num_nodes);
        Fs(carrierSpecies, nodes) = Fs(carrierSpecies, nodes) - source.generation';
        term = struct();
        term.barrier = barrier;
        term.source = source;
        term.nodes = nodes;
        term.free = quasiFermiFree(1:source.num_nodes);
        tunnelingTerms{end + 1} = term;
    end
end
hasTunneling = ~isempty(tunnelingTerms);
% trap-assisted tunneling: traps near a contact exchange carriers with its metal
trapTerms = {};
if isfield(ts, 'trap_tunneling')
    for t = 1:numel(ts.trap_tunneling)
        entry = ts.trap_tunneling{t};
        trapSetup = entry.setup;
        barrier = trapSetup.barrier;
        order = D3RP_barrier_frame_nodes(barrier, J);
        nodes = order(1:trapSetup.num_nodes);
        band = D3RP_barrier_frame_energies(barrier, model, phi, entry.metal_EF_eV, kT, vRNow);
        trap = D3RP_trap_tunneling_terms(trapSetup, D3RP_barrier_frame_positions_nm(barrier, mesh.x), band, c(trapSetup.trap, nodes), c(trapSetup.filled, nodes), V(nodes), conditions.T_anneal, conditions, needJac, D3RP_trap_node_shifts(trapSetup, model, band_shift, nodes));
        perArea = trap.rate.*V(nodes);
        for k = 1:numel(trapSetup.reactions)
            Fs(trapSetup.trap(k), nodes) = Fs(trapSetup.trap(k), nodes) + perArea(k, :);
            Fs(trapSetup.filled(k), nodes) = Fs(trapSetup.filled(k), nodes) - perArea(k, :);
        end
        term = struct();
        term.setup = trapSetup;
        term.barrier = barrier;
        term.trap = trap;
        term.nodes = nodes;
        term.per_area = perArea;
        trapTerms{end + 1} = term;
    end
end
hasTrapTunneling = ~isempty(trapTerms);
% interface states: capture and emission at their nodes (sheet rates)
if hasInterface
    states = D3RP_interface_states_terms(interface, y, nv, J, phi, c, dcdw, del, ddel, rho_c, model, conditions, ts, needJac);
    Fs = Fs + states.carrier_loss;
end
% dipole sheet species at the right face (D3RP_interface_reactions_build.m):
% psi there steps below the contact value by their step, and the surface
% densities of the right face follow it (non-degenerate: c_s = c_R e^{q step})
dipolarRight = hasInterface && isfield(interface, 'faces') && ~isempty(interface.faces) && isfield(interface.faces, 'has_dipole_right') && interface.faces.has_dipole_right;
if dipolarRight
    surfaceConcentrationsRight = bcR.c(:).*exp(q(:)*states.dipole_step_right);
    dcSurfaceRightDstep = q(:).*surfaceConcentrationsRight;
elseif ~mesh.symmetric
    surfaceConcentrationsRight = bcR.c(:);
end
% balance residual at the surface nodes before boundary conditions are
% applied = particle flux entering the crystal through that surface
aux.Fin_L = Fs(:, 1);
aux.Fin_R = Fs(:, J);
% Robin contacts: flux v*(c - c_s) into the contact; at a thermionic contact
% (D3RP_thermionic_contact_setup.m) v is raised by the image-force lowering
% at the field of the first cell
robL = bcL.type == 2;
[velocityL, dlnVelocityLInner, dlnVelocityLSurface, imageL] = local_robin_velocity(bcL, phi(1), phi(2), h(1), kT);
% (behind an interfacial layer the surface densities follow phi_1)
robinSurfaceL = bcL.c;
if interfacial || dipolar
    robinSurfaceL = surfaceConcentrationsLeft;
end
robinFluxL = velocityL.*(c(:, 1) - robinSurfaceL(:));
Fs(robL, 1) = Fs(robL, 1) + robinFluxL(robL);
dirL = bcL.type == 1;
hasRight = ~mesh.symmetric;
if hasRight
    robR = bcR.type == 2;
    [velocityR, dlnVelocityRInner, dlnVelocityRSurface, imageR] = local_robin_velocity(bcR, phi(J), phi(J-1), h(J-1), kT);
    robinFluxR = velocityR.*(c(:, J) - surfaceConcentrationsRight);
    Fs(robR, J) = Fs(robR, J) + robinFluxR(robR);
    dirR = bcR.type == 1;
else
    robR = false(Ns, 1);
    dirR = false(Ns, 1);
end

%% Poisson residual (with the fixed doping of a layered wafer, D3RP_mesh.m)
rho = q'*c;
if isfield(mesh, 'fixed_charge')
    rho = rho + mesh.fixed_charge;
end
Fp = zeros(1, J);
Fp(1:J-1) = Fp(1:J-1) - epsV.*dphi./h;
Fp(2:J) = Fp(2:J) + epsV.*dphi./h;
Fp = Fp - e*V.*rho;
if hasInterface
    Fp = Fp - e*states.charge;
    if interfacial
        % Gauss's law across the interfacial layer (metal at phi_metal)
        Fp(1) = Fp(1) + interface.layer.K*(phi(1) - interface.phi_metal - states.dipole_step);
    end
end

%% row scaling (does not change the Newton step; improves conditioning)
tout_ = [Dh.*Bp, zc].*dcdw + [zc, Dh.*Bm].*dcdw;
tin_ = [zc, Dh.*Bp.*cL] + [Dh.*Bm.*cR, zc];
scS = V.*(a0*dcdw/dt + gross) + tout_ + tin_ + tiny;
if hasInterface
    scS = scS + states.species_gross;
end
if hasGeneration
    scS(ts.generation_species, :) = scS(ts.generation_species, :) + repmat(ts.generation, 2, 1);
end
if hasBandToBandTunneling
    scS(btbt.electron, :) = scS(btbt.electron, :) + abs(btbtU).*V;
    scS(btbt.hole, :) = scS(btbt.hole, :) + abs(btbtU).*V;
end
if hasDefectSource
    scS = scS + ts.defect_source;
end
for t = 1:numel(tunnelingTerms)
    term = tunnelingTerms{t};
    carrierSpecies = term.barrier.species;
    scS(carrierSpecies, term.nodes) = scS(carrierSpecies, term.nodes) + abs(term.source.generation');
end
for t = 1:numel(trapTerms)
    term = trapTerms{t};
    for k = 1:numel(term.setup.reactions)
        scS(term.setup.trap(k), term.nodes) = scS(term.setup.trap(k), term.nodes) + abs(term.per_area(k, :));
        scS(term.setup.filled(k), term.nodes) = scS(term.setup.filled(k), term.nodes) + abs(term.per_area(k, :));
    end
end
% a thermionic contact row is dominated by its (lowered) emission term
scaleL = robL & imageL;
scS(scaleL, 1) = scS(scaleL, 1) + velocityL(scaleL).*dcdw(scaleL, 1);
if hasRight
    scaleR = robR & imageR;
    scS(scaleR, J) = scS(scaleR, J) + velocityR(scaleR).*dcdw(scaleR, J);
end
scS = 1./scS;
if isempty(band_shift)
    scP = 1./(epsV*([1./h, 0] + [0, 1./h]));
else
    scP = 1./([epsV./h, 0] + [0, epsV./h]);
end
if interfacial
    scP(1) = 1/(eps_first/h(1) + interface.layer.K);
end

% insulator nodes hold no species: c = 0 (w = ln c0), rows kept as Dirichlet
% rows (a contact node keeps its contact values below)
if hasInsulator
    Fs(:, insulator.nodes) = wv(:, insulator.nodes) - log(c0);
    scS(:, insulator.nodes) = 1;
end
%% Dirichlet rows
Fs(dirL, 1) = wv(dirL, 1) - log(surfaceConcentrationsLeft(dirL) + c0);
scS(dirL, 1) = 1;
if ~(isEFFree || interfacial)
    Fp(1) = phi(1) - bcL.phi;
    if dipolar
        Fp(1) = Fp(1) - states.dipole_step;
    end
    scP(1) = 1;
end
vR = 0;
if floating
    vR = y(end);
end
if hasRight
    Fs(dirR, J) = wv(dirR, J) - log(surfaceConcentrationsRight(dirR) + c0);
    scS(dirR, J) = 1;
    Fp(J) = phi(J) - bcR.phi + vR;
    if dipolarRight
        Fp(J) = Fp(J) + states.dipole_step_right;
    end
    scP(J) = 1;
end
if hasDatabases
    % a species is held at c = 0 where its layer's database does not have it
    Fs(database.species_absent) = wv(database.species_absent) - log(c0);
    scS(database.species_absent) = 1;
end
noScale = isfield(ts, 'noscale');
if noScale
    noScale = ts.noscale;
end
scStates = zeros(0, 1);
if hasInterface
    scStates = states.scale;
end
if noScale
    scP = ones(size(scP));
    scS = ones(size(scS));
    scStates = ones(size(scStates));
end
Fmat = [Fp.*scP; Fs.*scS];
F = Fmat(:);
if hasInterface
    F = [F; states.F.*scStates];
end

%% floating-wafer zero-current condition, or with an applied bias (ts.bias,
%% KROGER.D3RP1D_TD) the external circuit: the device voltage vR*kBT equals
%% the source voltage minus the drop on the series resistance,
%% vR - V/kBT + (R_s/kBT)*J_total = 0
biased = floating && isfield(ts, 'bias');
if floating
    Dd = -eps_first*(phi(2) - phi(1))/h(1);
    K = e*sum(q.*Flux(:, 1)) + (a0*Dd + ts.HD)/dt;
    scK = 1/(e*sum(abs(q).*(Dh(:, 1).*(Bp(:, 1).*cL(:, 1) + Bm(:, 1).*cR(:, 1)))) + a0*eps_first/(h(1)*dt) + tiny);
    allTerms = [tunnelingTerms, trapTerms];
    for t = 1:numel(allTerms)
        % tunneled carriers crossing the first face (the frame face of the
        % first device face: 1 at the left contact, J - 1 at the right)
        term = allTerms{t};
        if isfield(term, 'source')
            faceFlux = term.source.face_flux;
        else
            faceFlux = term.trap.face_flux;
        end
        firstFace = local_first_face(term.barrier, J);
        if firstFace <= numel(faceFlux)
            firstCurrent = term.barrier.charge*term.barrier.direction*e*faceFlux(firstFace);
            K = K + firstCurrent;
            scK = 1/(1/scK + abs(firstCurrent));
        end
    end
    if biased
        resistanceOverKT = ts.bias.R_over_kT;
        K = vR - ts.bias.V_over_kT + resistanceOverKT*K;
        scK = 1/(1 + resistanceOverKT/scK);
    end
    if noScale
        scK = 1;
    end
    F = [F; K*scK];
end

aux.c = c;
aux.Flux = Flux;
if hasInterface && any(states.crossing(:) ~= 0)
    % what the reactions of an interface between layers carry across its
    % boundary, so that the fluxes and currents are continuous there
    aux.Flux = Flux + states.crossing;
end
aux.rate = rate;
aux.Rp = Rp;
aux.rho = rho;
aux.del = del;
aux.D1 = -eps_first*(phi(2) - phi(1))/h(1);
% displacement field eps*E at every face (C/cm^2)
aux.D_faces = -epsV.*dphi./h;
if hasInterface
    % sheet densities of the interface states (cm^-2)
    aux.interface_n = states.n;
end
% one-way (drift + diffusion) charge fluxes at every face: the scale of the
% round-off of the net currents
aux.gross_current = e*(abs(q)'*(Dh.*(Bp.*cL + Bm.*cR)));
% tunneled carriers, per barrier: charge current along +x at every face
% (A/cm2), carrier particle flux along +x at every face, and the barrier's
% net current as a charge current along +x
if hasTunneling
    aux.tunneling = cell(1, numel(tunnelingTerms));
    for t = 1:numel(tunnelingTerms)
        term = tunnelingTerms{t};
        barrier = term.barrier;
        faceCurrent = D3RP_barrier_device_faces(barrier, barrier.charge*barrier.direction*e*term.source.face_flux, J - 1);
        entry = struct();
        entry.barrier = barrier;
        entry.generation = term.source.generation';
        entry.nodes = term.nodes;
        entry.face_current = faceCurrent;
        entry.face_flux = D3RP_barrier_device_faces(barrier, barrier.direction*term.source.face_flux, J - 1);
        entry.J_A_cm2 = barrier.charge*barrier.direction*term.source.J_net_A_cm2;
        entry.J_forward_A_cm2 = barrier.charge*barrier.direction*term.source.J_forward_A_cm2;
        entry.from_metal_A_cm2 = term.source.J_net_A_cm2;
        entry.forward_from_metal_A_cm2 = term.source.J_forward_A_cm2;
        entry.floor_eV = term.source.floor_eV;
        aux.tunneling{t} = entry;
        aux.gross_current = aux.gross_current + abs(faceCurrent);
    end
end
if hasTrapTunneling
    aux.trap_tunneling = cell(1, numel(trapTerms));
    for t = 1:numel(trapTerms)
        term = trapTerms{t};
        barrier = term.barrier;
        faceCurrent = D3RP_barrier_device_faces(barrier, barrier.charge*barrier.direction*e*term.trap.face_flux, J - 1);
        entry = struct();
        entry.barrier = barrier;
        entry.rate = term.trap.rate;
        entry.nodes = term.nodes;
        entry.face_current = faceCurrent;
        entry.face_flux = D3RP_barrier_device_faces(barrier, barrier.direction*term.trap.face_flux, J - 1);
        entry.J_A_cm2 = barrier.direction*term.trap.J_A_cm2;
        entry.level_eV = term.trap.level_eV;
        entry.transmission = term.trap.transmission;
        aux.trap_tunneling{t} = entry;
        aux.gross_current = aux.gross_current + abs(faceCurrent);
    end
end
if ~needJac
    Jm = [];
    return
end

%% Jacobian triplets (derivatives w.r.t. w = ln(c+c0): d/dw = dcdw * d/dc)
offs = nv*(0:J-1);
% time-derivative diagonal of species rows
rT = (2:nv)' + offs;
vT = a0*dcdw.*V/dt;
% reaction block: derivatives w.r.t. ln c times dlnc/dw = dcdw/c
tri = rx.tri;
[vRR, vMt0] = kinetic_reaction_jacobian(rx, Ef, Eb, rate, sR, ddel(icar, :));
vR_ = -(vRR).*V.*rho_c(tri.k, :);
rR_ = (1 + tri.i) + offs;
cR_ = (1 + tri.k) + offs;
% transport: Flux(i, j) between nodes j and j+1
ddel_c = ddel./max(c, tiny);
dFuL = (Dh.*Bp - G.*ddel_c(:, 1:J-1)).*dcdw(:, 1:J-1);
dFuR = (-Dh.*Bm + G.*ddel_c(:, 2:J)).*dcdw(:, 2:J);
dFpL = -G.*q;
dFpR = G.*q;
if ~isempty(saturation)
    % d Flux/d phi through the field dependence of the mobility
    dFsaturation = Flux(saturation.species, :).*dlnMobilityFactor;
    dFpL(saturation.species, :) = dFpL(saturation.species, :) - dFsaturation;
    dFpR(saturation.species, :) = dFpR(saturation.species, :) + dFsaturation;
end
offL = nv*(0:J-2);
offRt = nv*(1:J-1);
rowA = (2:nv)' + offL;
rowB = (2:nv)' + offRt;
colUL = rowA;
colUR = rowB;
colPL = repmat(1 + offL, Ns, 1);
colPR = repmat(1 + offRt, Ns, 1);
rF = [rowA(:); rowA(:); rowA(:); rowA(:); rowB(:); rowB(:); rowB(:); rowB(:)];
cF = [colUL(:); colUR(:); colPL(:); colPR(:); colUL(:); colUR(:); colPL(:); colPR(:)];
vF = [dFuL(:); dFuR(:); dFpL(:); dFpR(:); -dFuL(:); -dFuR(:); -dFpL(:); -dFpR(:)];
% site exclusion: Flux_i depends on c_k of every species k sharing a limited
% site with i, through gamma_i at both nodes of the face
hasPairs = hasSiteExclusion && ~isempty(siteExclusion.pair_i);
if hasPairs
    pairI = siteExclusion.pair_i;
    pairK = siteExclusion.pair_k;
    dgammaDc = D3RP_site_exclusion_coupling(siteExclusion, freeSites);
    exclusionLeft = -G(pairI, :).*dgammaDc(:, 1:J-1).*dcdw(pairK, 1:J-1);
    exclusionRight = G(pairI, :).*dgammaDc(:, 2:J).*dcdw(pairK, 2:J);
    rowFaceLeft = (1 + pairI) + offL;
    rowFaceRight = (1 + pairI) + offRt;
    colFaceLeft = (1 + pairK) + offL;
    colFaceRight = (1 + pairK) + offRt;
    rF = [rF; rowFaceLeft(:); rowFaceLeft(:); rowFaceRight(:); rowFaceRight(:)];
    cF = [cF; colFaceLeft(:); colFaceRight(:); colFaceLeft(:); colFaceRight(:)];
    vF = [vF; exclusionLeft(:); exclusionRight(:); -exclusionLeft(:); -exclusionRight(:)];
end
% Robin boundary terms (and the field dependence of the image-force
% lowering of a thermionic contact through phi at the first two nodes)
iRL = find(robL);
rRob = 1 + iRL;
cRob = 1 + iRL;
vRob = velocityL(iRL).*dcdw(iRL, 1);
if interfacial || dipolar
    % the surface densities follow phi_1
    rRob = [rRob; 1 + iRL];
    cRob = [cRob; ones(numel(iRL), 1)];
    vRob = [vRob; -velocityL(iRL).*dcSurfaceDphi(iRL)];
end
iImageL = find(robL & imageL);
rRob = [rRob; 1 + iImageL; 1 + iImageL];
cRob = [cRob; (1 + nv)*ones(numel(iImageL), 1); ones(numel(iImageL), 1)];
vRob = [vRob; robinFluxL(iImageL).*dlnVelocityLInner(iImageL); robinFluxL(iImageL).*dlnVelocityLSurface(iImageL)];
if hasRight
    iRR = find(robR);
    rRob = [rRob; 1 + iRR + nv*(J-1)];
    cRob = [cRob; 1 + iRR + nv*(J-1)];
    vRob = [vRob; velocityR(iRR).*dcdw(iRR, J)];
    iImageR = find(robR & imageR);
    rRob = [rRob; 1 + iImageR + nv*(J-1); 1 + iImageR + nv*(J-1)];
    cRob = [cRob; (1 + nv*(J-2))*ones(numel(iImageR), 1); (1 + nv*(J-1))*ones(numel(iImageR), 1)];
    vRob = [vRob; robinFluxR(iImageR).*dlnVelocityRInner(iImageR); robinFluxR(iImageR).*dlnVelocityRSurface(iImageR)];
    if dipolarRight
        % the surface densities follow the dipole step
        for kSheet = 1:numel(states.dipole_columns)
            rRob = [rRob; 1 + iRR + nv*(J-1)];
            cRob = [cRob; repmat(states.dipole_columns(kSheet), numel(iRR), 1)];
            vRob = [vRob; -velocityR(iRR).*dcSurfaceRightDstep(iRR)*states.dipole_right_values(kSheet)];
        end
    end
end
% Poisson rows
pr = 1 + offs;
pd = zeros(1, J);
pd(1:J-1) = pd(1:J-1) + epsV./h;
pd(2:J) = pd(2:J) + epsV./h;
if interfacial
    pd(1) = pd(1) + interface.layer.K;
end
rP = [pr(:); pr(1:J-1)'; pr(2:J)'];
cP = [pr(:); pr(2:J)'; pr(1:J-1)'];
vP = [pd(:); -epsV(:)./h(:); -epsV(:)./h(:)];
rPc = repmat(pr, Ns, 1);
cPc = (2:nv)' + offs;
vPc = -e*(q.*dcdw).*V;

I = [rT(:); rR_(:); rF; rRob; rP; rPc(:); pI];
Jc = [rT(:); cR_(:); cF; cRob; cP; cPc(:); pJ];
Vv = [vT(:); vR_(:); vF; vRob; vP; vPc(:); pV];

% mediated diffusion: dependence of the face diffusivity on the mediator
vMedL = [];
vMedR = [];
if hasMed
    spk = med.sp(med.pk);
    Phi = Bp(spk, :).*cL(spk, :) - Bm(spk, :).*cR(spk, :);
    Vm = (0.5*model.D_depth(spk).*med.pw).*Phi.*(1./h);
    vMedL = Vm.*dcdw(med.pm, 1:J-1);
    vMedR = Vm.*dcdw(med.pm, 2:J);
    rA = (1 + spk) + offL;
    rB = (1 + spk) + offRt;
    cL_ = (1 + med.pm) + offL;
    cR2 = (1 + med.pm) + offRt;
    I = [I; rA(:); rA(:); rB(:); rB(:)];
    Jc = [Jc; cL_(:); cR2(:); cL_(:); cR2(:)];
    Vv = [Vv; vMedL(:); vMedR(:); -vMedL(:); -vMedR(:)];
end
% mediated diffusion-limited reactions: d(rate_r)/d(w_m) = rate_r*B_rm/s_r*dc_m/dw_m
if hasMedR
    mt = rx.mt;
    vMt = -(vMt0).*dcdw(mt.m, :).*V;
    rMt = (1 + mt.i) + offs;
    cMt = (1 + mt.m) + offs;
    I = [I; rMt(:)];
    Jc = [Jc; cMt(:)];
    Vv = [Vv; vMt(:)];
end

% field dependence: d Rp_i/d phi through the factors,
% S_ir * (Ef_r dforward/dphi - Eb_r dbackward/dphi) of the node's
% neighbours, Ef and Eb without the factors
if hasEnhancement
    enhancedStoichiometry = rx.S(:, enhanced);
    speciesRows = (2:nv)' + offs;
    neighbourColumnsLeft = repmat(1 + nv*(fieldLeft - 1), Ns, 1);
    neighbourColumnsRight = repmat(1 + nv*(fieldRight - 1), Ns, 1);
    dRpLeft = full(enhancedStoichiometry*(forwardPlain.*dforwardDleft - backwardPlain.*dbackwardDleft));
    dRpRight = full(enhancedStoichiometry*(forwardPlain.*dforwardDright - backwardPlain.*dbackwardDright));
    I = [I; speciesRows(:); speciesRows(:)];
    Jc = [Jc; neighbourColumnsLeft(:); neighbourColumnsRight(:)];
    volumeBySpecies = repmat(V, Ns, 1);
    Vv = [Vv; -dRpLeft(:).*volumeBySpecies(:); -dRpRight(:).*volumeBySpecies(:)];
end
% band-to-band tunneling: d U/d w of the electron and hole at the node, d U/d
% phi at the two neighbours that set the field
if hasBandToBandTunneling
    for carrier = [btbt.electron, btbt.hole]
        carrierRows = 1 + carrier + offs;
        I = [I; carrierRows(:); carrierRows(:); carrierRows(:); carrierRows(:)];
        Jc = [Jc; (1 + btbt.electron + offs)'; (1 + btbt.hole + offs)'; (1 + nv*(btbtLeft - 1))'; (1 + nv*(btbtRight - 1))'];
        Vv = [Vv; (btbtDn.*dcdw(btbt.electron, :).*V)'; (btbtDp.*dcdw(btbt.hole, :).*V)'; (btbtDleft.*V)'; (btbtDright.*V)'];
    end
end
% tunneling: dense block of the carrier rows and the nodes within the depth
% (frame energies b = s (E_band - E_F(metal) - kT phi), f = s (E_F,carrier -
% E_F(metal)), E_F,carrier = car_E - kT phi + sgn kT (ln c - ln N + del); at
% the right contact E_F(metal) moves with kT vR)
vRRows = [];
vRValues = [];
extraCols = [];
extraValues = [];
currentVR = 0;
for t = 1:numel(tunnelingTerms)
    term = tunnelingTerms{t};
    barrier = term.barrier;
    source = term.source;
    nodes = term.nodes;
    carrierSpecies = barrier.species;
    count = numel(nodes);
    dquasiFermiDw = barrier.sign*model.car_sgn(barrier.carrier_index)*kT*(1 + ddel(carrierSpecies, nodes)).*rho_c(carrierSpecies, nodes);
    dquasiFermiDw(~term.free) = 0;
    generationDphi = -barrier.sign*kT*(source.dgeneration_db + source.dgeneration_df);
    generationDw = source.dgeneration_df.*dquasiFermiDw;
    carrierRows = repmat((1 + carrierSpecies + nv*(nodes - 1))', 1, count);
    phiColumns = repmat(1 + nv*(nodes - 1), count, 1);
    carrierColumns = repmat(1 + carrierSpecies + nv*(nodes - 1), count, 1);
    I = [I; carrierRows(:); carrierRows(:)];
    Jc = [Jc; phiColumns(:); carrierColumns(:)];
    Vv = [Vv; -generationDphi(:); -generationDw(:)];
    if floating && strcmp(barrier.side, 'right')
        vRRows = [vRRows; (1 + carrierSpecies + nv*(nodes - 1))'];
        vRValues = [vRValues; -sum(generationDphi, 2)];
    end
    firstFace = local_first_face(barrier, J);
    if floating && firstFace <= numel(source.face_flux)
        factor = barrier.charge*barrier.direction*e;
        fluxDphi = -barrier.sign*kT*(source.dface_flux_db(firstFace, :) + source.dface_flux_df(firstFace, :));
        fluxDw = source.dface_flux_df(firstFace, :).*dquasiFermiDw;
        extraCols = [extraCols; (1 + nv*(nodes - 1))'; (1 + carrierSpecies + nv*(nodes - 1))'];
        extraValues = [extraValues; factor*fluxDphi'; factor*fluxDw'];
        if strcmp(barrier.side, 'right')
            currentVR = currentVR + sum(factor*fluxDphi);
        end
    end
end

% trap-assisted tunneling: trap rows at the nodes within the depth
for t = 1:numel(trapTerms)
    term = trapTerms{t};
    trapSetup = term.setup;
    trap = term.trap;
    nodes = term.nodes;
    barrier = term.barrier;
    trapNodes = numel(nodes);
    trapNodeOffsets = nv*(nodes - 1);
    trapCount = numel(trapSetup.reactions);
    % d rate/d phi = -s kT d rate/d b (reactions x m x m)
    trapDrateDphi = -barrier.sign*kT*trap.drate_db;
    trapPhiColumns = repmat(1 + trapNodeOffsets, trapNodes, 1);
    trapVolume = V(nodes);
    trapSpeciesList = {trapSetup.trap, trapSetup.filled};
    trapSigns = [1, -1];
    trapDrateDc = {trap.drate_dtrap, trap.drate_dfilled};
    for k = 1:trapCount
        dratePhi = reshape(trapDrateDphi(k, :, :), trapNodes, trapNodes);
        for side = 1:2
            species = trapSpeciesList{side}(k);
            rowSign = trapSigns(side);
            speciesRows = repmat((1 + species + trapNodeOffsets)', 1, trapNodes);
            I = [I; speciesRows(:)];
            Jc = [Jc; trapPhiColumns(:)];
            Vv = [Vv; reshape(rowSign*dratePhi.*trapVolume', [], 1)];
            for partnerSide = 1:2
                partner = trapSpeciesList{partnerSide}(k);
                drateDc = trapDrateDc{partnerSide}(k, :);
                I = [I; (1 + species + trapNodeOffsets)'];
                Jc = [Jc; (1 + partner + trapNodeOffsets)'];
                Vv = [Vv; (rowSign*drateDc.*dcdw(partner, nodes).*trapVolume)'];
            end
            if floating && strcmp(barrier.side, 'right')
                vRRows = [vRRows; (1 + species + trapNodeOffsets)'];
                vRValues = [vRValues; sum(rowSign*dratePhi.*trapVolume', 2)];
            end
        end
    end
    firstFace = local_first_face(barrier, J);
    if floating && firstFace <= numel(trap.face_flux)
        % d(face flux at the first face)/d: the frame nodes beyond that face
        factor = barrier.charge*barrier.direction*e;
        beyond = (firstFace + 1):trapNodes;
        beyondNodes = nodes(beyond);
        beyondVolume = V(beyondNodes);
        trapFluxDphi = zeros(1, trapNodes);
        for k = 1:trapCount
            dratePhi = reshape(trapDrateDphi(k, beyond, :), numel(beyond), trapNodes);
            trapFluxDphi = trapFluxDphi + beyondVolume*dratePhi;
            extraCols = [extraCols; (1 + trapSetup.trap(k) + nv*(beyondNodes - 1))'; (1 + trapSetup.filled(k) + nv*(beyondNodes - 1))'];
            extraValues = [extraValues; (factor*trap.drate_dtrap(k, beyond).*dcdw(trapSetup.trap(k), beyondNodes).*beyondVolume)'; (factor*trap.drate_dfilled(k, beyond).*dcdw(trapSetup.filled(k), beyondNodes).*beyondVolume)'];
        end
        extraCols = [extraCols; (1 + trapNodeOffsets)'];
        extraValues = [extraValues; factor*trapFluxDphi'];
        if strcmp(barrier.side, 'right')
            currentVR = currentVR + sum(factor*trapFluxDphi);
        end
    end
end
if ~isempty(vRRows)
    % right contact: E_F(metal) moves with kT vR, which shifts the frame
    % energies as phi does at every node
    I = [I; vRRows];
    Jc = [Jc; N*ones(numel(vRRows), 1)];
    Vv = [Vv; vRValues];
end

% floating row and column
if floating
    rowK = N;
    iSp = (1:Ns)';
    cK = [1 + iSp; 1 + iSp + nv; 1; 1 + nv];
    vK = [e*q.*dFuL(:, 1); e*q.*dFuR(:, 1); e*sum(q.*dFpL(:, 1)) + a0*eps_first/(h(1)*dt); e*sum(q.*dFpR(:, 1)) - a0*eps_first/(h(1)*dt)];
    if hasMed
        cK = [cK; 1 + med.pm; 1 + med.pm + nv];
        vK = [vK; e*q(spk).*vMedL(:, 1); e*q(spk).*vMedR(:, 1)];
    end
    if hasPairs
        cK = [cK; 1 + pairK; 1 + pairK + nv];
        vK = [vK; e*q(pairI).*exclusionLeft(:, 1); e*q(pairI).*exclusionRight(:, 1)];
    end
    cK = [cK; extraCols];
    vK = [vK; extraValues];
    if currentVR ~= 0
        cK = [cK; N];
        vK = [vK; currentVR];
    end
    if biased
        cK = [cK; N];
        vK = [resistanceOverKT*vK; 1];
    end
    I = [I; rowK*ones(numel(cK), 1)];
    Jc = [Jc; cK];
    Vv = [Vv; vK];
end

if hasInterface
    I = [I; states.rows];
    Jc = [Jc; states.cols];
    Vv = [Vv; states.values];
end

% remove rows that are Dirichlet, then add their identity entries
isDir = false(N, 1);
if hasInsulator
    insulatorRows = (1 + (1:Ns)') + nv*(find(insulator.nodes) - 1);
    isDir(insulatorRows(:)) = true;
end
isDir(1) = ~(isEFFree || interfacial);
isDir(1 + find(dirL)) = true;
if hasDatabases
    [absentSpecies, absentNodes] = find(database.species_absent);
    isDir(1 + absentSpecies + nv*(absentNodes - 1)) = true;
end
if hasRight
    isDir(1 + nv*(J-1)) = true;
    isDir(1 + find(dirR) + nv*(J-1)) = true;
end
keep = ~isDir(I);
I = I(keep);
Jc = Jc(keep);
Vv = Vv(keep);
dI = find(isDir);
I = [I; dI];
Jc = [Jc; dI];
Vv = [Vv; ones(numel(dI), 1)];
if dipolar
    % the contact potential steps with the dipole densities
    dipoleFactor = 1;
    if interfacial
        dipoleFactor = interface.layer.K;
    end
    I = [I; ones(numel(states.dipole_columns), 1)];
    Jc = [Jc; states.dipole_columns(:)];
    Vv = [Vv; -dipoleFactor*states.dipole_values(:)];
end
if dipolarRight
    % the right contact potential and the Dirichlet densities there step
    % with the dipole densities
    rightSpecies = find(dirR);
    if hasDatabases
        rightSpecies = find(dirR(:) & ~database.species_absent(:, J));
    end
    dlnSurfaceRight = dcSurfaceRightDstep./(surfaceConcentrationsRight + c0);
    for kSheet = 1:numel(states.dipole_columns)
        I = [I; 1 + nv*(J-1); 1 + rightSpecies + nv*(J-1)];
        Jc = [Jc; repmat(states.dipole_columns(kSheet), 1 + numel(rightSpecies), 1)];
        Vv = [Vv; states.dipole_right_values(kSheet); -dlnSurfaceRight(rightSpecies)*states.dipole_right_values(kSheet)];
    end
end
if isEFFree || interfacial || dipolar
    % the Dirichlet values depend on the surface Fermi level (phi_1)
    surfaceSpecies = find(dirL);
    if hasDatabases
        surfaceSpecies = find(dirL(:) & ~database.species_absent(:, 1));
    end
    I = [I; 1 + surfaceSpecies];
    Jc = [Jc; ones(numel(surfaceSpecies), 1)];
    Vv = [Vv; -dlncSurfaceDphi(surfaceSpecies)];
end
if floating && hasRight
    I = [I; 1 + nv*(J-1)];
    Jc = [Jc; N];
    Vv = [Vv; 1];
end
Jm = sparse(I, Jc, Vv, N, N);

sc = [scP; scS];
sc = sc(:);
sc = [sc; scStates];
if floating
    sc = [sc; scK];
end
Jm = spdiags(sc, 0, N, N)*Jm;
end

function [velocity, dlnInner, dlnSurface, isLowered] = local_robin_velocity(bc, phiSurface, phiInner, h, kT)
% Robin velocities of one contact (Ns x 1) with the image-force lowering of a
% thermionic contact (D3RP_image_force_factor.m): velocity, d ln(velocity)/d
% phiInner, d ln(velocity)/d phiSurface and the mask of the lowered species.
velocity = bc.v(:);
Ns = numel(velocity);
hasImageForce = isfield(bc, 'image_force_charge') && any(bc.image_force_charge ~= 0);
if ~hasImageForce
    dlnInner = zeros(Ns, 1);
    dlnSurface = zeros(Ns, 1);
    isLowered = false(Ns, 1);
    return
end
[factor, dlnInner, dlnSurface] = D3RP_image_force_factor(bc, phiSurface, phiInner, h, kT);
velocity = velocity.*factor;
isLowered = bc.image_force_charge(:) ~= 0;
end


function face = local_first_face(barrier, J)
% the frame face of the first device face (between nodes 1 and 2): 1 at the
% left contact, J - 1 at the right
if strcmp(barrier.side, 'left')
    face = 1;
else
    face = J - 1;
end
end
