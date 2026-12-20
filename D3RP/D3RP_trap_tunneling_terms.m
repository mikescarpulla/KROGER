function out = D3RP_trap_tunneling_terms(setup, x_nm, barrier, cTrap, cFilled, volume, T, conditions, needDerivatives, nodeShifts)
% The exchange of carriers between the metal of a Schottky contact and the
% traps at the frame nodes 1..m within the depth (m = setup.num_nodes,
% D3RP_trap_tunneling_setup.m), in the frame of setup.barrier
% (D3RP_barrier_make.m: energies s (E - E_F(metal)), positions from the
% contact), used by D3RP_assemble.m.  Written here for electrons; per
% reaction X + e -> X- and node (metal -> trap, cm^-3 s^-1):
%   R = M kf Nc P [c_X f_m - c_X- (1 - f_m)]
%   f_m = a_m/(K + a_m), a_m = Nc exp(-b/kT), b = E_c - E_F(metal)
% K = kb/kf of the reaction; the metal is treated as Nc states at the trap
% level filled with the metal's Fermi level, so R vanishes when the trap is
% in equilibrium with the metal.  The trap level is E_T - E_F(metal) = b +
% kT ln(K/Nc), and P the WKB transmission from the metal to the node,
%   P = exp(-2 int_0^x sqrt(2 m (U - E_T))/hbar dx')  over U > E_T,
% with U the image-force lowered barrier of D3RP_schottky_tunneling_source.m
% (the mass and eps of setup.barrier.constants, the barrier linear
% in each cell, midpoints of setup.sub_points equal parts of each cell).
%   x_nm         frame node positions from the contact (nm)
%   barrier      the barrier b at the frame nodes (eV)
%   cTrap        the trap species X at the nodes 1..m (reactions x m, cm^-3)
%   cFilled      the filled traps X- at the nodes 1..m (reactions x m)
%   volume       control volumes of the nodes (cm)
%   T            temperature (K)
% Returns a struct:
%   rate          R (reactions x m)
%   face_flux     carriers from the metal across the frame faces 1..m-1 (between
%                 nodes k and k+1: the nodes beyond it; 1/(cm2 s), column)
%   J_A_cm2       the net exchange current of the traps beyond the contact
%                 node, q e sum R V over the nodes 2..m (A/cm2, q the
%                 carrier's charge: -1 electrons, +1 holes): the part of the
%                 current that the tunneling carries across the first face.
%                 The traps at the contact node exchange with the metal
%                 too, but that loop (metal, traps and the carriers the
%                 contact holds there) crosses no face
%   level_eV      s (E_T - E_F(metal)) (reactions x m)
%   transmission  P (reactions x m)
%   num_nodes     m
% and with needDerivatives drate_db (reactions x m x m, with respect to the
% barrier at the nodes), drate_dtrap and drate_dfilled (reactions x m).
% nodeShifts (optional; position-dependent levels, D3RP_band_profile.m and
% D3RP_image_potential_shift.m; [] = the material values at every node): a
% struct with ln_K (reactions x m, ln K + sum_i S_ir s_i at the nodes), ln_N
% (1 x m, ln N of the carrier at the nodes) and image (1 x m, eV, the
% carrier's image energy image_g, which the barrier b leaves out).  The trap
% level is then E_T = b + image + kT (ln K - ln N): its depth below the local
% band follows the shifts of the trap's own charge states
% (D3RP_trap_node_shifts.m).
% pyKROGER: pykroger.d3rp.trap_tunneling.trap_tunneling_terms
if nargin < 10
    nodeShifts = [];
end
si = D3RP_si_constants();
charge = si.elementary_charge_C;
hbar = si.reduced_planck_J_s;
electron_mass = si.electron_mass_kg;
eps0 = si.vacuum_permittivity_F_m;
mass = setup.barrier.constants.mass;
eps_r = setup.barrier.constants.eps_r;
kT = conditions.kB*T;
m = setup.num_nodes;
nodesX = reshape(x_nm(1:m), [], 1);
b = reshape(barrier(1:m), 1, []);
volume = reshape(volume(1:m), 1, []);
% midpoints of sub_points equal parts of every cell between the nodes 1..m
subPoints = setup.sub_points;
numCells = m - 1;
fractions = ((1:subPoints)' - 0.5)/subPoints;
cellWidths = diff(nodesX);
cells = kron((1:numCells)', ones(subPoints, 1));
rightWeight = repmat(fractions, numCells, 1);
leftWeight = 1 - rightWeight;
lengths = cellWidths(cells)/subPoints;
positions = nodesX(cells) + rightWeight.*cellWidths(cells);
u = leftWeight.*b(cells)' + rightWeight.*b(cells + 1)';
image = charge./(16*pi*eps_r*eps0*positions*1e-9);
uEffective = u - image;
kappaScale = sqrt(2*mass*electron_mass*charge)/hbar*1e-9;
numSub = numel(cells);
% the sub-points between the metal and node j: those in cells < j (m x S)
before = repmat(cells', m, 1) < repmat((1:m)', 1, numSub);
% interpolation of the barrier at the sub-points from the nodes (S x m)
interpolation = sparse((1:numSub)', cells, leftWeight, numSub, m) + sparse((1:numSub)', cells + 1, rightWeight, numSub, m);
reactionCount = numel(setup.reactions);
if isempty(nodeShifts)
    lnK = setup.ln_K(:);
    lnN = setup.ln_N*ones(1, m);
    bFull = b;
else
    lnK = nodeShifts.ln_K(:, 1:m);
    lnN = reshape(nodeShifts.ln_N(1:m), 1, []);
    bFull = b + reshape(nodeShifts.image(1:m), 1, []);
end
lnActivity = lnN - bFull/kT;
occupancy = local_sigmoid(lnActivity - lnK);
level = bFull + kT*(lnK - lnN);
transmission = zeros(reactionCount, m);
dexponentDb = zeros(reactionCount, m, m);
for k = 1:reactionCount
    excess = repmat(uEffective', m, 1) - repmat(level(k, :)', 1, numSub);
    forbidden = (excess > 0) & before;
    root = sqrt(excess.*forbidden);
    exponent = 2*kappaScale*(root*lengths);
    transmission(k, :) = exp(-exponent');
    if needDerivatives
        safeRoot = root;
        safeRoot(~forbidden) = 1;
        inverseRoot = forbidden.*repmat(lengths', m, 1)./safeRoot;
        % through U at the sub-points and through E_T (= b_j + const)
        dexponent = kappaScale*full(inverseRoot*interpolation);
        dexponent = dexponent - diag(kappaScale*sum(inverseRoot, 2));
        dexponentDb(k, :, :) = reshape(dexponent, [1, m, m]);
    end
end
prefactor = setup.coupling*exp(setup.ln_kf(:) + lnN);
balance = cTrap.*occupancy - cFilled.*(1 - occupancy);
rate = prefactor.*transmission.*balance;
nodeFlux = sum(rate.*volume, 1);
tail = fliplr(cumsum(fliplr(nodeFlux)));
out = struct();
out.rate = rate;
out.face_flux = tail(2:m)';
out.J_A_cm2 = setup.barrier.charge*conditions.q*sum(nodeFlux(2:end));
out.level_eV = level;
out.transmission = transmission;
out.num_nodes = m;
if ~needDerivatives
    return
end
drateDb = -(prefactor.*balance.*transmission).*dexponentDb;
doccupancyDb = -occupancy.*(1 - occupancy)/kT;
diagonalPart = prefactor.*transmission.*(cTrap + cFilled).*doccupancyDb;
for j = 1:m
    drateDb(:, j, j) = drateDb(:, j, j) + diagonalPart(:, j);
end
out.drate_db = drateDb;
out.drate_dtrap = prefactor.*transmission.*occupancy;
out.drate_dfilled = -prefactor.*transmission.*(1 - occupancy);
end


function y = local_sigmoid(z)
% 1/(1 + exp(-z)), with full relative precision far into either tail
y = exp(-(max(-z, 0) + log1p(exp(-abs(z)))));
end
