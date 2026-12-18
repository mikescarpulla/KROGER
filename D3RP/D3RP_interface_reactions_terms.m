function out = D3RP_interface_reactions_terms(faces, nSheet, dndzSheet, phi, c, lnc, rho_c, del, ddel, kT, Ns, J, nv, needJac, bandShift)
% Net rates of the interface reactions (D3RP_interface_reactions_build.m) at
% the current iterate: production (n_sheet x 1) and gross turnover of the
% sheet species, the bulk species' losses (Ns x J, to add to their
% balances) and gross turnover (for row scaling), crossing (Ns x J-1: what
% the reactions of an interface between layers deliver to the node behind
% its boundary, per area, as a flux across the mesh face of the boundary;
% for the fluxes and currents of the results), the net, forward and
% backward rate of every reaction, and with needJac the Jacobian triplets
% (global 1-based indices; the sheet unknown u is nv*J + first_unknown + u).
% rho_c: d ln c/d w of the bulk unknowns.  bandShift (Ns x J, or [];
% optional): dg/kBT - d ln N of the band profile (D3RP_node_shift.m), added
% to eta0 of the bulk terms; every term is at its own node (t_node).
% Python: pykroger.d3rp.interface_reactions (face_terms).
R = numel(faces.r_lnkf);
nS = faces.n_sheet;
out = struct();
out.production = zeros(nS, 1);
out.gross = zeros(nS, 1);
out.species_loss = zeros(Ns, J);
out.species_gross = zeros(Ns, J);
out.crossing = zeros(Ns, J - 1);
out.rate = zeros(R, 1);
out.forward = zeros(R, 1);
out.backward = zeros(R, 1);
out.rows = [];
out.cols = [];
out.values = [];
if R == 0
    return
end
if nargin < 15
    bandShift = [];
end
tiny = 1e-300;
tr = faces.t_reaction;
kind = faces.t_kind;
index = faces.t_index;
nu = faces.t_nu;
side = faces.t_side;
node = faces.t_node;
phi = phi(:);
nSheet = nSheet(:);
dndzSheet = dndzSheet(:);
% activity (log) of every term and eta0 with its electrostatic and degeneracy parts
lnA = zeros(numel(tr), 1);
eta0 = faces.t_eta0 + faces.t_charge*kT.*phi(node);
isFace = kind == 0;
isSheet = kind == 1;
isEmpty = kind == 2;
faceIndex = sub2ind([Ns, J], index(isFace), node(isFace));
lnA(isFace) = lnc(faceIndex);
eta0(isFace) = eta0(isFace) + kT*del(faceIndex);
if ~isempty(bandShift)
    eta0(isFace) = eta0(isFace) + kT*bandShift(faceIndex);
end
lnA(isSheet) = log(max(nSheet(index(isSheet)), tiny));
empty = zeros(numel(faces.site_density), 1);
if ~isempty(faces.site_density)
    occupied = accumarray(faces.s_site, nSheet, [numel(faces.site_density), 1]);
    empty = max(faces.site_density - occupied, 0);
end
lnA(isEmpty) = log(max(empty(index(isEmpty)), tiny));
reac = side < 0;
lnf = faces.r_lnkf + accumarray(tr(reac), nu(reac).*lnA(reac), [R, 1]);
dG = accumarray(tr, side.*nu.*eta0, [R, 1]);
lnb = faces.r_lnkf + dG/kT + accumarray(tr(~reac), nu(~reac).*lnA(~reac), [R, 1]);
forward = exp(min(lnf, 690));
backward = exp(min(lnb, 690));
backward(faces.r_irreversible) = 0;
rate = forward - backward;
out.rate = rate;
out.forward = forward;
out.backward = backward;
grossR = forward + backward;
% production of every term: +nu R for products, -nu R for reactants
change = side.*nu.*rate(tr);
turnover = nu.*grossR(tr);
if any(isSheet)
    out.production = accumarray(index(isSheet), change(isSheet), [nS, 1]);
    out.gross = accumarray(index(isSheet), turnover(isSheet), [nS, 1]);
end
if any(isFace)
    out.species_loss = accumarray([index(isFace), node(isFace)], -change(isFace), [Ns, J]);
    out.species_gross = accumarray([index(isFace), node(isFace)], turnover(isFace), [Ns, J]);
end
behind = isFace & node > faces.r_node(tr);
if any(behind)
    out.crossing = accumarray([index(behind), node(behind) - 1], change(behind), [Ns, J - 1]);
end
% occupants of a site in reactions with its empty sites
emptyTerms = find(isEmpty);
for t = emptyTerms'
    members = faces.s_site == index(t);
    out.gross(members) = out.gross(members) + turnover(t);
end
if ~needJac
    return
end

% derivatives of forward and backward with respect to the unknowns: dE/d(ln a_t)
% = nu_t E (forward: reactant terms; backward: product terms), and the
% electrostatic and degeneracy parts of eta0 in the backward rate
sheetOffset = nv*J + faces.first_unknown;
reverse = ~faces.r_irreversible;
rows = [];
cols = [];
values = [];
for r = 1:R
    members = find(tr == r);
    % rows that hold this reaction's rate, with their weights: sheet rows
    % -side*nu (F = ... - production), bulk rows -side*nu (the loss)
    targetRows = [];
    targetWeights = [];
    for t = members'
        if kind(t) == 1
            targetRows(end+1, 1) = sheetOffset + index(t);
            targetWeights(end+1, 1) = -side(t)*nu(t);
        elseif kind(t) == 0
            targetRows(end+1, 1) = 1 + index(t) + nv*(node(t) - 1);
            targetWeights(end+1, 1) = -side(t)*nu(t);
        end
    end
    if isempty(targetRows)
        continue
    end
    derivCols = [];
    derivValues = [];
    for t = members'
        j = node(t);
        if side(t) < 0
            dForward = nu(t)*forward(r);
            dBackward = 0;
        else
            dForward = 0;
            if reverse(r)
                dBackward = nu(t)*backward(r);
            else
                dBackward = 0;
            end
        end
        switch kind(t)
            case 0
                s = index(t);
                % d ln a/dw = dlnc/dw; the backward rate also holds side*nu*delta (eta0)
                dRate = (dForward - dBackward)*rho_c(s, j);
                if reverse(r)
                    dRate = dRate - backward(r)*side(t)*nu(t)*ddel(s, j)*rho_c(s, j);
                end
                derivCols(end+1, 1) = 1 + s + nv*(j - 1);
                derivValues(end+1, 1) = dRate;
            case 1
                u = index(t);
                a = max(nSheet(u), tiny);
                derivCols(end+1, 1) = sheetOffset + u;
                derivValues(end+1, 1) = (dForward - dBackward)*dndzSheet(u)/a;
            case 2
                a = max(empty(index(t)), tiny);
                occupants = find(faces.s_site == index(t));
                for u = occupants'
                    derivCols(end+1, 1) = sheetOffset + u;
                    derivValues(end+1, 1) = -(dForward - dBackward)*dndzSheet(u)/a;
                end
        end
    end
    % the electrostatic part of eta0 in the backward rate: d(lnb)/d phi_j =
    % sum side nu q over the terms at node j
    if reverse(r)
        memberNodes = unique(node(members));
        for j = memberNodes'
            atNode = members(node(members) == j);
            qSum = sum(side(atNode).*nu(atNode).*faces.t_charge(atNode));
            if qSum ~= 0
                derivCols(end+1, 1) = 1 + nv*(j - 1);
                derivValues(end+1, 1) = -backward(r)*qSum;
            end
        end
    end
    nTargets = numel(targetRows);
    nDerivs = numel(derivCols);
    rows = [rows; kron(targetRows, ones(nDerivs, 1))];
    cols = [cols; repmat(derivCols, nTargets, 1)];
    values = [values; kron(targetWeights, ones(nDerivs, 1)).*repmat(derivValues, nTargets, 1)];
end
out.rows = rows;
out.cols = cols;
out.values = values;
end
