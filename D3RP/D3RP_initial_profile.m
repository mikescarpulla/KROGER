function [Y0, info] = D3RP_initial_profile(model, conditions, mesh, cbulk, E_ref, bcL, bcR, layer_bulk, interface)
% Initial state at t = 0 for the isothermal anneal.
% Every defect family keeps its (uniform) bulk total, but its chargestates,
% the carriers and the STH are put in electronic quasi-equilibrium with a
% flat electron electrochemical potential E_ref, and Poisson's equation is
% solved for the resulting band bending (surface Fermi level pinned at the
% surface values in bcL/bcR).  Surface (Dirichlet) species are then set to
% their surface values.  Returns Y0 (nv x J): row 1 = psi/kBT, rows 2.. = ln(c).
% If conditions.init_mode is 'user' and conditions has init_user_C (Ns x J),
% it gives the family totals profile instead of a uniform bulk (without it,
% the uniform bulk of conditions.init_user_cbulk is used).
% Layered wafer (layer_bulk from D3RP_initial_bulk.m, mesh.layer_weights and
% mesh.fixed_charge from D3RP_mesh.m): each family total is that of the
% layers in each control volume, and the fixed doping is part of the charge.
% Interface states (interface, D3RP_interface_states_build.m, optional):
% their equilibrium sheet charge is part of the charge of their nodes.
kT = conditions.kB*conditions.T_anneal;
J = mesh.J;
Ns = model.Ns;
nfam = numel(model.fam_names);
Cfam = zeros(nfam, 1);
for f = 1:nfam
    Cfam(f) = sum(cbulk(model.fam_members{f}));
end
Cfam = repmat(Cfam, 1, J);
hasLayers = nargin > 7 && ~isempty(layer_bulk);
if hasLayers
    for f = 1:nfam
        Cfam(f, :) = sum(layer_bulk.c(model.fam_members{f}, :), 1)*mesh.layer_weights;
    end
end
hasInterface = nargin > 8 && ~isempty(interface);
fixedCharge = zeros(1, J);
if isfield(mesh, 'fixed_charge')
    fixedCharge = mesh.fixed_charge;
end
isUserProfile = strcmp(conditions.init_mode, 'user') && isfield(conditions, 'init_user_C');
if isUserProfile
    Cu = conditions.init_user_C;
    for f = 1:nfam
        Cfam(f, :) = sum(Cu(model.fam_members{f}, :), 1);
    end
end

% permittivity of every face (the layers' own with position-dependent bands)
epsV = D3RP_face_permittivity(model, conditions, J - 1)*conditions.eps0*kT;
h = mesh.h;
V = mesh.V;
e = conditions.q;
phi = zeros(1, J);
phi(1) = bcL.phi;
hasRight = ~mesh.symmetric;
if hasRight
    phi(J) = bcR.phi;
end
dirRow = false(1, J);
dirRow(1) = true;
dirRow(J) = hasRight;
for it = 1:400
    EFloc = E_ref + kT*phi;
    [c, dc] = local_qe_concentrations(model, conditions, conditions.T_anneal, EFloc, Cfam);
    rho = model.q'*c + fixedCharge;
    drho = (model.q'*dc)*kT;
    dphi = phi(2:J) - phi(1:J-1);
    F = zeros(1, J);
    F(1:J-1) = F(1:J-1) - epsV.*dphi./h;
    F(2:J) = F(2:J) + epsV.*dphi./h;
    F = F - e*V.*rho;
    dmain = zeros(1, J);
    dmain(1:J-1) = dmain(1:J-1) + epsV./h;
    dmain(2:J) = dmain(2:J) + epsV./h;
    dmain = dmain - e*V.*drho;
    if hasInterface
        [states, dstates] = D3RP_interface_states_equilibrium(interface, phi, E_ref, kT);
        F = F - e*D3RP_interface_states_charge(interface, states, J);
        dmain = dmain - e*D3RP_interface_states_charge(interface, dstates, J);
    end
    dlow = -epsV./h;
    dup = -epsV./h;
    F(dirRow) = 0;
    dmain(dirRow) = 1;
    if dirRow(1)
        dup(1) = 0;
    end
    if dirRow(J)
        dlow(J-1) = 0;
    end
    A = spdiags([[dlow 0]' dmain' [0 dup]'], [-1 0 1], J, J);
    step = -(A\F')';
    stepmax = max(abs(step));
    lam = min(1, 5/max(stepmax, 1e-300));
    phi = phi + lam*step;
    isDone = stepmax < 1e-10;
    if isDone
        break
    end
end
info.qe_iterations = it;
info.qe_final_step = stepmax;
EFloc = E_ref + kT*phi;
c = local_qe_concentrations(model, conditions, conditions.T_anneal, EFloc, Cfam);
% a free surface Fermi level ('equilibrium'): the surface starts in the
% initial bulk state (bcL.phi = 0 is then only the gauge of the solve)
isEFFree = isfield(bcL, 'EF_free') && bcL.EF_free;
if ~isEFFree
    isDirL = bcL.type == 1;
    c(isDirL, 1) = bcL.c(isDirL);
end
if hasRight
    isDirR = bcR.type == 1;
    c(isDirR, J) = bcR.c(isDirR);
end
c = max(c, 1e-200);
Y0 = [phi; log(c)];
end

function [c, dc] = local_qe_concentrations(model, conditions, T, EFloc, Cfam)
% quasi-equilibrium concentrations at the local Fermi level, with the band
% profile of a layered wafer when there is one (D3RP_band_profile.m)
if isfield(model, 'band_profile') && ~isempty(model.band_profile)
    [c, dc] = D3RP_profile_qe_concentrations(model, conditions, T, EFloc, Cfam);
else
    [c, dc] = kinetic_qe_concentrations(model, conditions, T, EFloc, Cfam);
end
end
