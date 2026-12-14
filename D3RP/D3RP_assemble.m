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
% (delta: degeneracy correction of the electronic carriers, site-exclusion
% excess of the species on limited site types, D3RP_site_exclusion_setup.m)
% with D = model.D_depth, the diffusivity along the depth direction of the
% wafer (conditions.depth_direction, core/diffusion_coefficients.m), times
% mu(E)/mu0 for a carrier with a saturation velocity
% (D3RP_velocity_saturation_inputs.m).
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
% hole (ts.generation_species).
% Tunneling feedback (ts.tunneling, conditions.schottky_tunneling_feedback,
% D3RP_schottky_tunneling_source.m): the electrons that tunnel through the
% left Schottky barrier are a generation term of the electron balance at
% their exit points, computed from the barrier and E_Fn of the current
% iterate; their flux across the first face adds -e*flux to the total
% current, and the Jacobian holds the dense block of the nodes within the
% tunneling depth.
% Interface states (ts.interface, D3RP_interface_states_build.m): their rate
% rows (a0*n + H)/dt - production follow the node rows; their captures are
% losses of the carriers at their node, and their charge is a sheet charge in
% the Poisson row of their node.  With an interfacial layer at the left
% contact the first Poisson row is Gauss's law across the layer,
% ... + (eps_i*kBT/delta)*(phi_1 - phi_metal) = 0, phi_1 is solved and the
% contact species' surface densities follow phi_1.
% Trap-assisted tunneling (ts.trap_tunneling: metal_EF_eV and setup,
% conditions.schottky_trap_tunneling_*, D3RP_trap_tunneling_terms.m): traps
% within the depth exchange electrons with the metal at rate R (metal ->
% trap), a loss of the empty trap and a gain of the filled one at their
% node; the electrons cross the faces between the contact and the node, so
% -e times their flux at the first face is part of the total current, and
% the Jacobian holds the dense block of the trap rows and the phi of the
% nodes within the depth.  Field enhancement (ts.field_enhancement,
% conditions.trap_field_enhancement_reactions, D3RP_field_enhancement_factor.m):
% the forward and backward rates of the chosen reactions times 1 + Gamma(F)
% at each node (Hurkx), with the derivatives through the field at the node.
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
%      ts.generation_species; optional ts.tunneling (metal_EF_eV, floor_eV);
%      optional ts.interface and ts.H_interface (interface states);
%      optional ts.trap_tunneling and ts.field_enhancement.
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
epsV = conditions.eps_r*conditions.eps0*kT;
q = model.q;
if isEFFree
    EFsNow = bcL.E_ref + kT*phi(1);
    surfaceConcentrationsLeft = D3RP_surface_concentrations(model, conditions, bcL, EFsNow);
    % d ln(c_s + c0)/d phi_1 by a finite difference (carriers: Fermi-Dirac)
    dphiFiniteDifference = 1e-6;
    surfaceConcentrationsShifted = D3RP_surface_concentrations(model, conditions, bcL, EFsNow + kT*dphiFiniteDifference);
    dlncSurfaceDphi = (log(surfaceConcentrationsShifted + c0) - log(surfaceConcentrationsLeft + c0))/dphiFiniteDifference;
elseif interfacial
    % interfacial layer at the left contact: phi_1 is solved and the surface
    % densities follow it (non-degenerate)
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
[del(icar, :), ddel(icar, :)] = carrier_degeneracy(lnc(icar, :) - model.lnN(icar), model.car_is_band, model.car_degen, conditions);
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
[Bp, dBp] = kinetic_bernoulli(xarg);
[Bm, dBm] = kinetic_bernoulli(-xarg);
Dh = model.D_depth*(1./h);
med = model.med;
hasMed = med.n > 0;
if hasMed
    am = med.A*c;
    amf = 0.5*(am(:, 1:J-1) + am(:, 2:J));
    Dh(med.sp, :) = (model.D_depth(med.sp)*(1./h)).*amf;
end
% velocity saturation of the carriers (D3RP_velocity_saturation_inputs.m):
% the face diffusivity times mu(E)/mu0 with E the field at the face
saturation = D3RP_velocity_saturation_inputs(conditions, model);
if ~isempty(saturation)
    [mobilityFactor, dlnMobilityFactor] = D3RP_face_mobility_factor(saturation, dphi, h, kT);
    Dh(saturation.species, :) = Dh(saturation.species, :).*mobilityFactor;
end
cL = c(:, 1:J-1);
cR = c(:, 2:J);
Flux = Dh.*(Bp.*cL - Bm.*cR);
G = Dh.*(dBp.*cL + dBm.*cR);

%% reactions (mass action, shared with the 0D kinetic SQ: core/kinetic_reaction_rates.m)
rx = model.rx;
hasMedR = rx.nmed > 0;
[Ef, Eb, rate, Rp, gross, sR] = kinetic_reaction_rates(rx, c, lnc, del(icar, :));
% field enhancement of chosen capture reactions (Hurkx): both directions
% times 1 + Gamma(F) at the node
hasEnhancement = isfield(ts, 'field_enhancement') && ~isempty(ts.field_enhancement);
if hasEnhancement
    enhancement = ts.field_enhancement;
    [enhancementFactor, denhancementDleft, denhancementDright, fieldLeft, fieldRight] = D3RP_field_enhancement_factor(enhancement, phi, mesh.x, conditions);
    enhanced = enhancement.reactions;
    % the rates without the factor
    enhancedRate = rate(enhanced, :);
    Ef(enhanced, :) = Ef(enhanced, :).*enhancementFactor;
    Eb(enhanced, :) = Eb(enhanced, :).*enhancementFactor;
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
% optical generation of electron-hole pairs, per control volume
hasGeneration = isfield(ts, 'generation');
if hasGeneration
    Fs(ts.generation_species, :) = Fs(ts.generation_species, :) - repmat(ts.generation, 2, 1);
end
% tunneling through the left Schottky barrier: electrons generated at their
% exit points (ts.tunneling: metal_EF_eV and the step's energy floor)
hasTunneling = isfield(ts, 'tunneling');
if hasTunneling
    ie = model.ie;
    electron = find(icar == ie, 1);
    electronSign = model.car_sgn(electron);
    metalEF = ts.tunneling.metal_EF_eV;
    xTunneling = (mesh.x - mesh.x(1))*1e7;
    barrierTunneling = model.bands.Ec - metalEF - kT*phi;
    EFnTunneling = model.car_E(electron) - kT*phi + electronSign*kT*(lnc(ie, :) - model.lnN(ie) + del(ie, :)) - metalEF;
    % far below the energy floor the backflow is nil; E_Fn is held there so
    % that nodes nearly empty of electrons (ln c -> -inf) give no huge
    % derivatives through the exit-point interpolation
    EFnLowest = ts.tunneling.floor_eV - 40*kT;
    EFnFree = (EFnTunneling > EFnLowest) & (c(ie, :) > 1e-200);
    EFnTunneling(~EFnFree) = EFnLowest;
    tunnelingSource = D3RP_schottky_tunneling_source(xTunneling, barrierTunneling, EFnTunneling, conditions.T_anneal, conditions, ts.tunneling.floor_eV, needJac);
    tunnelingNodes = tunnelingSource.num_nodes;
    Fs(ie, 1:tunnelingNodes) = Fs(ie, 1:tunnelingNodes) - tunnelingSource.generation';
end
% trap-assisted tunneling: traps within the depth exchange electrons with the metal
hasTrapTunneling = isfield(ts, 'trap_tunneling') && ~isempty(ts.trap_tunneling);
if hasTrapTunneling
    trapSetup = ts.trap_tunneling.setup;
    trapNodes = trapSetup.num_nodes;
    trapElectron = find(icar == model.ie, 1);
    trapBarrier = model.car_E(trapElectron) - ts.trap_tunneling.metal_EF_eV - kT*phi;
    trapTerms = D3RP_trap_tunneling_terms(trapSetup, (mesh.x - mesh.x(1))*1e7, trapBarrier, c(trapSetup.trap, 1:trapNodes), c(trapSetup.filled, 1:trapNodes), V(1:trapNodes), conditions.T_anneal, conditions, needJac);
    trapPerArea = trapTerms.rate.*V(1:trapNodes);
    for k = 1:numel(trapSetup.reactions)
        Fs(trapSetup.trap(k), 1:trapNodes) = Fs(trapSetup.trap(k), 1:trapNodes) + trapPerArea(k, :);
        Fs(trapSetup.filled(k), 1:trapNodes) = Fs(trapSetup.filled(k), 1:trapNodes) - trapPerArea(k, :);
    end
end
% interface states: capture and emission at their nodes (sheet rates)
if hasInterface
    states = D3RP_interface_states_terms(interface, y, nv, J, phi, c, dcdw, del, ddel, rho_c, model, conditions, ts, needJac);
    Fs = Fs + states.carrier_loss;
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
if interfacial
    robinSurfaceL = surfaceConcentrationsLeft;
end
robinFluxL = velocityL.*(c(:, 1) - robinSurfaceL(:));
Fs(robL, 1) = Fs(robL, 1) + robinFluxL(robL);
dirL = bcL.type == 1;
hasRight = ~mesh.symmetric;
if hasRight
    robR = bcR.type == 2;
    [velocityR, dlnVelocityRInner, dlnVelocityRSurface, imageR] = local_robin_velocity(bcR, phi(J), phi(J-1), h(J-1), kT);
    robinFluxR = velocityR.*(c(:, J) - bcR.c);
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
Fp(1:J-1) = Fp(1:J-1) - epsV*dphi./h;
Fp(2:J) = Fp(2:J) + epsV*dphi./h;
Fp = Fp - e*V.*rho;
if hasInterface
    Fp = Fp - e*states.charge;
    if interfacial
        % Gauss's law across the interfacial layer (metal at phi_metal)
        Fp(1) = Fp(1) + interface.layer.K*(phi(1) - interface.phi_metal);
    end
end

%% row scaling (does not change the Newton step; improves conditioning)
tout_ = [Dh.*Bp, zc].*dcdw + [zc, Dh.*Bm].*dcdw;
tin_ = [zc, Dh.*Bp.*cL] + [Dh.*Bm.*cR, zc];
scS = V.*(a0*dcdw/dt + gross) + tout_ + tin_ + tiny;
if hasGeneration
    scS(ts.generation_species, :) = scS(ts.generation_species, :) + repmat(ts.generation, 2, 1);
end
if hasTunneling
    scS(ie, 1:tunnelingNodes) = scS(ie, 1:tunnelingNodes) + abs(tunnelingSource.generation');
end
if hasTrapTunneling
    for k = 1:numel(trapSetup.reactions)
        scS(trapSetup.trap(k), 1:trapNodes) = scS(trapSetup.trap(k), 1:trapNodes) + abs(trapPerArea(k, :));
        scS(trapSetup.filled(k), 1:trapNodes) = scS(trapSetup.filled(k), 1:trapNodes) + abs(trapPerArea(k, :));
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
scP = 1./(epsV*([1./h, 0] + [0, 1./h]));
if interfacial
    scP(1) = 1/(epsV/h(1) + interface.layer.K);
end

%% Dirichlet rows
Fs(dirL, 1) = wv(dirL, 1) - log(surfaceConcentrationsLeft(dirL) + c0);
scS(dirL, 1) = 1;
if ~(isEFFree || interfacial)
    Fp(1) = phi(1) - bcL.phi;
    scP(1) = 1;
end
vR = 0;
if floating
    vR = y(end);
end
if hasRight
    Fs(dirR, J) = wv(dirR, J) - log(bcR.c(dirR) + c0);
    scS(dirR, J) = 1;
    Fp(J) = phi(J) - bcR.phi + vR;
    scP(J) = 1;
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
    Dd = -epsV*(phi(2) - phi(1))/h(1);
    K = e*sum(q.*Flux(:, 1)) + (a0*Dd + ts.HD)/dt;
    scK = 1/(e*sum(abs(q).*(Dh(:, 1).*(Bp(:, 1).*cL(:, 1) + Bm(:, 1).*cR(:, 1)))) + a0*epsV/(h(1)*dt) + tiny);
    if hasTunneling
        % tunneled electrons crossing the first face
        K = K - e*tunnelingSource.face_flux(1);
        scK = 1/(1/scK + e*abs(tunnelingSource.face_flux(1)));
    end
    if hasTrapTunneling && ~isempty(trapTerms.face_flux)
        % electrons from the metal into traps beyond the first face
        K = K - e*trapTerms.face_flux(1);
        scK = 1/(1/scK + e*abs(trapTerms.face_flux(1)));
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
aux.rate = rate;
aux.Rp = Rp;
aux.rho = rho;
aux.del = del;
aux.D1 = -epsV*(phi(2) - phi(1))/h(1);
% displacement field eps*E at every face (C/cm^2)
aux.D_faces = -epsV*dphi./h;
if hasInterface
    % sheet densities of the interface states (cm^-2)
    aux.interface_n = states.n;
end
% one-way (drift + diffusion) charge fluxes at every face: the scale of the
% round-off of the net currents
aux.gross_current = e*(abs(q)'*(Dh.*(Bp.*cL + Bm.*cR)));
if hasTunneling
    % charge current of the tunneled electrons at every face (A/cm2)
    tunnelingFaceCurrent = zeros(1, J - 1);
    tunnelingFaceCurrent(1:tunnelingNodes - 1) = -e*tunnelingSource.face_flux';
    aux.tunneling = struct();
    aux.tunneling.generation = tunnelingSource.generation';
    aux.tunneling.face_current = tunnelingFaceCurrent;
    aux.tunneling.first_face_flux = tunnelingSource.face_flux(1);
    aux.tunneling.J_net_A_cm2 = tunnelingSource.J_net_A_cm2;
    aux.tunneling.J_forward_A_cm2 = tunnelingSource.J_forward_A_cm2;
    aux.tunneling.floor_eV = tunnelingSource.floor_eV;
    aux.gross_current = aux.gross_current + abs(tunnelingFaceCurrent);
end
if hasTrapTunneling
    % charge current of the electrons from the metal into traps at every face (A/cm2)
    trapFaceCurrent = zeros(1, J - 1);
    trapFaceCurrent(1:numel(trapTerms.face_flux)) = -e*trapTerms.face_flux';
    trapFirstFaceFlux = 0;
    if ~isempty(trapTerms.face_flux)
        trapFirstFaceFlux = trapTerms.face_flux(1);
    end
    aux.trap_tunneling = struct();
    aux.trap_tunneling.rate = trapTerms.rate;
    aux.trap_tunneling.face_current = trapFaceCurrent;
    aux.trap_tunneling.first_face_flux = trapFirstFaceFlux;
    aux.trap_tunneling.J_A_cm2 = trapTerms.J_A_cm2;
    aux.trap_tunneling.level_eV = trapTerms.level_eV;
    aux.trap_tunneling.transmission = trapTerms.transmission;
    aux.gross_current = aux.gross_current + abs(trapFaceCurrent);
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
if interfacial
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
vP = [pd(:); -epsV./h(:); -epsV./h(:)];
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

% field enhancement: d Rp_i/d phi through 1 + Gamma(F),
% S_ir * rate_r (without the factor) * dfactor/dphi of the node's neighbours
if hasEnhancement
    enhancedStoichiometry = rx.S(:, enhanced);
    speciesRows = (2:nv)' + offs;
    neighbourColumnsLeft = repmat(1 + nv*(fieldLeft - 1), Ns, 1);
    neighbourColumnsRight = repmat(1 + nv*(fieldRight - 1), Ns, 1);
    dRpLeft = full(enhancedStoichiometry*(enhancedRate.*denhancementDleft));
    dRpRight = full(enhancedStoichiometry*(enhancedRate.*denhancementDright));
    I = [I; speciesRows(:); speciesRows(:)];
    Jc = [Jc; neighbourColumnsLeft(:); neighbourColumnsRight(:)];
    volumeBySpecies = repmat(V, Ns, 1);
    Vv = [Vv; -dRpLeft(:).*volumeBySpecies(:); -dRpRight(:).*volumeBySpecies(:)];
end
% (b = Ec - E_F(metal) - kT phi, E_Fn = car_E - kT phi + sgn kT (ln c - ln N + del))
if hasTunneling
    nodes = 0:tunnelingNodes - 1;
    dEFnDw = electronSign*kT*(1 + ddel(ie, 1:tunnelingNodes)).*rho_c(ie, 1:tunnelingNodes);
    dEFnDw(~EFnFree(1:tunnelingNodes)) = 0;
    generationDphi = -kT*(tunnelingSource.dgeneration_db + tunnelingSource.dgeneration_df);
    generationDw = tunnelingSource.dgeneration_df.*dEFnDw;
    electronRows = repmat((1 + ie + nv*nodes)', 1, tunnelingNodes);
    phiColumns = repmat(1 + nv*nodes, tunnelingNodes, 1);
    electronColumns = repmat(1 + ie + nv*nodes, tunnelingNodes, 1);
    I = [I; electronRows(:); electronRows(:)];
    Jc = [Jc; phiColumns(:); electronColumns(:)];
    Vv = [Vv; -generationDphi(:); -generationDw(:)];
    fluxDphi = -kT*(tunnelingSource.dface_flux_db(1, :) + tunnelingSource.dface_flux_df(1, :));
    fluxDw = tunnelingSource.dface_flux_df(1, :).*dEFnDw;
end

% trap-assisted tunneling: trap rows at the nodes within the depth
if hasTrapTunneling
    trapNodeOffsets = nv*(0:trapNodes - 1);
    trapCount = numel(trapSetup.reactions);
    % d rate/d phi = -kT d rate/d b (reactions x m x m)
    trapDrateDphi = -kT*trapTerms.drate_db;
    trapPhiColumns = repmat(1 + trapNodeOffsets, trapNodes, 1);
    trapVolume = V(1:trapNodes);
    trapSpeciesList = {trapSetup.trap, trapSetup.filled};
    trapSigns = [1, -1];
    trapDrateDc = {trapTerms.drate_dtrap, trapTerms.drate_dfilled};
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
                Vv = [Vv; (rowSign*drateDc.*dcdw(partner, 1:trapNodes).*trapVolume)'];
            end
        end
    end
end

% floating row and column
if floating
    rowK = N;
    iSp = (1:Ns)';
    cK = [1 + iSp; 1 + iSp + nv; 1; 1 + nv];
    vK = [e*q.*dFuL(:, 1); e*q.*dFuR(:, 1); e*sum(q.*dFpL(:, 1)) + a0*epsV/(h(1)*dt); e*sum(q.*dFpR(:, 1)) - a0*epsV/(h(1)*dt)];
    if hasMed
        cK = [cK; 1 + med.pm; 1 + med.pm + nv];
        vK = [vK; e*q(spk).*vMedL(:, 1); e*q(spk).*vMedR(:, 1)];
    end
    if hasPairs
        cK = [cK; 1 + pairK; 1 + pairK + nv];
        vK = [vK; e*q(pairI).*exclusionLeft(:, 1); e*q(pairI).*exclusionRight(:, 1)];
    end
    if hasTunneling
        cK = [cK; (1 + nv*nodes)'; (1 + ie + nv*nodes)'];
        vK = [vK; -e*fluxDphi'; -e*fluxDw'];
    end
    if hasTrapTunneling && trapNodes > 1
        % d(face_flux(1))/d: the nodes beyond the first face
        beyond = 2:trapNodes;
        beyondVolume = V(beyond);
        trapFluxDphi = zeros(1, trapNodes);
        for k = 1:trapCount
            dratePhi = reshape(trapDrateDphi(k, beyond, :), numel(beyond), trapNodes);
            trapFluxDphi = trapFluxDphi + beyondVolume*dratePhi;
            cK = [cK; (1 + trapSetup.trap(k) + nv*(beyond - 1))'; (1 + trapSetup.filled(k) + nv*(beyond - 1))'];
            vK = [vK; (-e*trapTerms.drate_dtrap(k, beyond).*dcdw(trapSetup.trap(k), beyond).*beyondVolume)'; (-e*trapTerms.drate_dfilled(k, beyond).*dcdw(trapSetup.filled(k), beyond).*beyondVolume)'];
        end
        cK = [cK; (1 + trapNodeOffsets)'];
        vK = [vK; -e*trapFluxDphi'];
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
isDir(1) = ~(isEFFree || interfacial);
isDir(1 + find(dirL)) = true;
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
if isEFFree || interfacial
    % the Dirichlet values depend on the surface Fermi level (phi_1)
    surfaceSpecies = find(dirL);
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
