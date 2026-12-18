function out = D3RP_interface_states_terms(interface, y, nv, J, phi, c, dcdw, del, ddel, rho_c, model, conditions, ts, needJac)
% Rates of the interface states (D3RP_interface_states_build.m) at the
% current iterate: residual rows of the state unknowns, (a0*n + H)/dt -
% production, the carriers' losses (Ns x J, to add to their balances), the
% sheet charge of every node (1 x J, units of e per cm^2) and the Jacobian
% triplets (global 1-based indices).
% Python: pykroger.d3rp.interface_states (interface_terms).
kT = conditions.kB*conditions.T_anneal;
c0 = conditions.solver.c_shift;
nU = interface.n_unknowns;
Ns = model.Ns;
z = y(nv*J + (1:nU));
z = z(:);
dndz = exp(z);
n = max(dndz - c0, 0);
a = interface.t_upper;
b = interface.t_lower;
node = interface.t_node;
A = n(a);
B = n(b);
production = zeros(nU, 1);
gross = zeros(nU, 1);
colZ = nv*J + (1:nU)';

% carriers
m = interface.m_transition;
s = interface.m_species;
j = node(m);
sgn = interface.m_sign;
coefficient = interface.m_coefficient;
icar = model.icar(:);
carrierOfSpecies = zeros(Ns, 1);
carrierOfSpecies(icar) = 1:numel(icar);
k = carrierOfSpecies(s);
% density of the carrier with its Fermi level at the level: ln c1 =
% ln N + sgn (Ec - d - E_k)/kBT - delta (independent of phi)
carrierIndex = sub2ind([Ns, J], s, j);
carrierSign = model.car_sgn(:);
nodeLnN = interface.node_lnN(carrierIndex);
nodeEc = interface.node_Ec(:);
nodeLevel = interface.node_car_E(sub2ind(size(interface.node_car_E), k, j));
lnc1 = nodeLnN(:) + carrierSign(k).*(nodeEc(j) - interface.t_depth(m) - nodeLevel(:))/kT - del(carrierIndex);
c1 = exp(lnc1);
carrier = c(carrierIndex);
isElectron = sgn < 0;
% electron-like: R = coef (c A - c1 B), A loses; hole-like: R = coef (c B - c1 A), A gains
take = B(m);
take(isElectron) = A(m(isElectron));
give = A(m);
give(isElectron) = B(m(isElectron));
forward = coefficient.*carrier.*take;
backward = coefficient.*c1.*give;
R = forward - backward;
signA = ones(numel(m), 1);
signA(isElectron) = -1;
production = production + accumarray(a(m), signA.*R, [nU, 1]);
production = production + accumarray(b(m), -signA.*R, [nU, 1]);
gross = gross + accumarray(a(m), forward + backward, [nU, 1]);
gross = gross + accumarray(b(m), forward + backward, [nU, 1]);
carrierLoss = accumarray([s, j], R, [Ns, J]);

% the metal (left or right contact; the right metal's Fermi level moves
% with the device voltage, E_ref + kBT vR)
tM = find(interface.t_metal > 0);
if ~isempty(tM)
    phiNodes = phi(:);
    nodeEc = interface.node_Ec(:);
    rightMetal = interface.t_right(tM);
    vR = 0;
    if any(rightMetal)
        vR = y(end);
    end
    x = (interface.metal_EF_eV + kT*vR*rightMetal - (nodeEc(node(tM)) - interface.t_depth(tM)) + kT*phiNodes(node(tM)))/kT;
    % occupied (lower state) share in equilibrium with the metal
    share = local_expit(x);
    rate = interface.t_metal(tM);
    RMetal = rate.*(A(tM).*share - B(tM).*(1 - share));
    production = production + accumarray(a(tM), -RMetal, [nU, 1]);
    production = production + accumarray(b(tM), RMetal, [nU, 1]);
    grossMetal = rate.*(A(tM).*share + B(tM).*(1 - share));
    gross = gross + accumarray(a(tM), grossMetal, [nU, 1]);
    gross = gross + accumarray(b(tM), grossMetal, [nU, 1]);
end

% interfaces at the faces (D3RP_interface_reactions_build.m): interface
% reactions of the sheet species, the bulk species at the face nodes and the
% reservoirs, and the potential step of the dipole sheet species
faces = [];
if isfield(interface, 'faces')
    faces = interface.faces;
end
face = [];
speciesGross = zeros(Ns, J);
crossing = zeros(Ns, J - 1);
dipoleStep = 0;
dipoleColumns = zeros(0, 1);
dipoleValues = zeros(0, 1);
dipoleStepRight = 0;
dipoleRightValues = zeros(0, 1);
if ~isempty(faces)
    sheet = faces.first_unknown + (1:faces.n_sheet)';
    lnc = log(max(c, 1e-300));
    face = D3RP_interface_reactions_terms(faces, n(sheet), dndz(sheet), phi, c, lnc, rho_c, del, ddel, kT, Ns, J, nv, needJac, D3RP_node_shift(model, kT));
    production(sheet) = production(sheet) + face.production;
    gross(sheet) = gross(sheet) + face.gross;
    carrierLoss = carrierLoss + face.species_loss;
    speciesGross = face.species_gross;
    crossing = face.crossing;
    % the potential steps of the dipole sheet species across the left
    % contact and across the right face
    if faces.has_dipole || faces.has_dipole_right
        dipoleColumns = nv*J + sheet;
    end
    if faces.has_dipole
        dipoleStep = faces.s_dipole_left'*n(sheet);
        dipoleValues = faces.s_dipole_left.*dndz(sheet);
    end
    if faces.has_dipole_right
        dipoleStepRight = faces.s_dipole_right'*n(sheet);
        dipoleRightValues = faces.s_dipole_right.*dndz(sheet);
    end
end

if isfield(ts, 'H_interface')
    H = ts.H_interface(:);
else
    H = -n;
end
a0 = ts.a0;
dt = ts.dt;
out = struct();
out.n = n;
out.F = (a0*n + H)/dt - production;
% the steady residual (D3RP_steady_state.m) has no time term to scale a
% sheet species by: its row is scaled as if over steady_state_time_s, so a
% rate far below its density over that time (e.g. capture of the vanishing
% electrons at a reverse-biased contact) does not set the scale, and the
% same term damps its Newton step (below)
steady_floor = zeros(numel(n), 1);
if isfield(ts, 'steady_scale_time_s') && ~isempty(faces)
    steady_floor(sheet) = dndz(sheet)/ts.steady_scale_time_s;
end
out.scale = 1./(a0*dndz/dt + gross + steady_floor + 1e-300);
out.carrier_loss = carrierLoss;
out.charge = D3RP_interface_states_charge(interface, n, J);
out.species_gross = speciesGross;
out.crossing = crossing;
if isempty(face)
    out.face_rate = zeros(0, 1);
else
    out.face_rate = face.rate;
end
out.dipole_step = dipoleStep;
out.dipole_columns = dipoleColumns;
out.dipole_values = dipoleValues;
out.dipole_step_right = dipoleStepRight;
out.dipole_right_values = dipoleRightValues;
out.rows = [];
out.cols = [];
out.values = [];
if ~needJac
    return
end

% time derivative (in the steady residual, the sheet species' term over
% steady_state_time_s in the Jacobian alone: it damps the Newton step of a
% sheet species that no rate resolves and leaves the residual as it is)
rows = colZ;
cols = colZ;
values = a0*dndz/dt + steady_floor;
% carrier captures: dR/d(carrier w), dR/d(z of take), dR/d(z of give)
colCarrier = 1 + s + nv*(j - 1);
dRdw = coefficient.*take.*dcdw(carrierIndex) + backward.*ddel(carrierIndex).*rho_c(carrierIndex);
takeIndex = b(m);
takeIndex(isElectron) = a(m(isElectron));
giveIndex = a(m);
giveIndex(isElectron) = b(m(isElectron));
dRdTake = coefficient.*carrier.*dndz(takeIndex);
dRdGive = -coefficient.*c1.*dndz(giveIndex);
% production of a: -R (electron-like) or +R (hole-like); of b: the opposite
unknownRows = {a(m), b(m)};
unknownSigns = {signA, -signA};
derivativeCols = {colCarrier, nv*J + takeIndex, nv*J + giveIndex};
derivatives = {dRdw, dRdTake, dRdGive};
for u = 1:2
    row = nv*J + unknownRows{u};
    for d = 1:3
        rows = [rows; row];
        cols = [cols; derivativeCols{d}];
        values = [values; -unknownSigns{u}.*derivatives{d}];
    end
end
% carrier rows: + R (the loss), rows of the carrier at node j
for d = 1:3
    rows = [rows; colCarrier];
    cols = [cols; derivativeCols{d}];
    values = [values; derivatives{d}];
end
% the metal: dR_m/dA, dR_m/dB, dR_m/dphi
if ~isempty(tM)
    dshare = share.*(1 - share);
    dRmdA = rate.*share.*dndz(a(tM));
    dRmdB = -rate.*(1 - share).*dndz(b(tM));
    dRmdphi = rate.*(A(tM) + B(tM)).*dshare;
    metalRows = {a(tM), b(tM)};
    metalSigns = [-1, 1];
    metalCols = {nv*J + a(tM), nv*J + b(tM), 1 + nv*(node(tM) - 1)};
    metalDerivatives = {dRmdA, dRmdB, dRmdphi};
    for u = 1:2
        row = nv*J + metalRows{u};
        for d = 1:3
            rows = [rows; row];
            cols = [cols; metalCols{d}];
            values = [values; -metalSigns(u)*metalDerivatives{d}];
        end
        % the right metal's Fermi level moves with vR (the last unknown)
        if any(rightMetal)
            rows = [rows; row(rightMetal)];
            cols = [cols; repmat(numel(y), nnz(rightMetal), 1)];
            values = [values; -metalSigns(u)*dRmdphi(rightMetal)];
        end
    end
end
% interface reactions
if ~isempty(face) && ~isempty(face.rows)
    rows = [rows; face.rows];
    cols = [cols; face.cols];
    values = [values; face.values];
end
% Poisson rows: -e * sum q n at the node
rows = [rows; 1 + nv*(interface.u_node - 1)];
cols = [cols; colZ];
values = [values; -conditions.q*interface.u_charge.*dndz];
out.rows = rows;
out.cols = cols;
out.values = values;
end

function out = local_expit(x)
% 1/(1 + exp(-x)) without overflow
out = zeros(size(x));
positive = x >= 0;
out(positive) = 1./(1 + exp(-x(positive)));
ex = exp(x(~positive));
out(~positive) = ex./(1 + ex);
end
