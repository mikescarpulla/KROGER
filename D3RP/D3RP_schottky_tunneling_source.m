function source = D3RP_schottky_tunneling_source(x_nm, barrier, EFn, T, conditions, floor_eV, need_derivatives, constants)
% The electrons that tunnel through the left Schottky barrier as a
% generation term at their exit points (conditions.schottky_tunneling_feedback,
% used by D3RP_assemble.m).  The current per energy is that of
% D3RP_schottky_tunneling_net.m (Li, Jena, Xing, J. Appl. Phys. 131, 015702
% (2022), https://doi.org/10.1063/5.0070668, with the backflow kept); the
% electrons that tunnel at energy E appear at x_t(E), split linearly between
% the two nodes of its cell.
%   x_nm              node positions from the metal (nm)
%   barrier           E_c - E_F(metal) at the nodes (eV)
%   EFn               E_Fn - E_F(metal) at the nodes (eV)
%   T                 temperature (K)
%   conditions        schottky_tunneling_mass, schottky_ifl_eps_r,
%                     schottky_richardson_A_cm2K2
%   floor_eV          the energy floor, held fixed during a time step ([]:
%                     found here, as D3RP_schottky_tunneling_net.m does)
%   need_derivatives  true: also the derivatives
% Returns a struct over the nodes 1..m+1 of the cells within 200 nm
% (num_nodes = m + 1):
%   generation        electrons added at each node (1/(cm2 s), positive for
%                     electrons from the metal; column)
%   face_flux         electron particle flux from the metal side across the
%                     control-volume face between nodes j and j+1, j = 1..m
%                     (1/(cm2 s)); the charge current there is -e*face_flux
%   J_net_A_cm2       the net tunneling current (A/cm2, metal to semiconductor)
%   J_forward_A_cm2   its metal-to-semiconductor part alone (no backflow)
%   floor_eV          the energy floor used
% and, with need_derivatives, dgeneration_db, dgeneration_df (nodes x nodes)
% and dface_flux_db, dface_flux_df (faces x nodes): derivatives with respect
% to the barrier (b) and E_Fn (f) at the nodes, with the floor held fixed.
% pyKROGER: pykroger.d3rp.schottky_tunneling.tunneling_source
% constants (optional; D3RP_barrier_carrier_constants.m): the mass, eps_r
% and Richardson constant of a barrier's carrier, in place of the electron
% values of conditions.
% conditions.schottky_tunneling_exit_spread (tau > 0; off when absent, empty
% or 0): the smooth exit of D3RP_schottky_tunneling_exit_shares.m, every
% share of every bin put at its own exit point.
depth_nm = 200;
num_energies = 200;
sub_points = 8;
floor_tolerance = 1e-9;
deepest_eV = -20;
si = D3RP_si_constants();
charge = si.elementary_charge_C;
hbar = si.reduced_planck_J_s;
electron_mass = si.electron_mass_kg;
eps0 = si.vacuum_permittivity_F_m;
boltzmann_eV = si.boltzmann_eV_K;
if nargin < 8
    constants = [];
end
[mass, eps_r, richardson] = D3RP_barrier_constant_values(conditions, constants);
kT = boltzmann_eV*T;
x_nm = x_nm(:);
barrier = barrier(:);
EFn = EFn(:);
total_nodes = numel(x_nm);

% midpoints of sub_points equal parts of every cell within depth_nm
num_cells = sum(x_nm < depth_nm);
num_cells = min(max(num_cells, 1), total_nodes - 1);
num_nodes = num_cells + 1;
fractions = ((1:sub_points)' - 0.5)/sub_points;
cell_widths = diff(x_nm(1:num_nodes));
cells = kron((1:num_cells)', ones(sub_points, 1));
right_weight = repmat(fractions, num_cells, 1);
left_weight = 1 - right_weight;
lengths = cell_widths(cells)/sub_points;
positions = x_nm(cells) + right_weight.*cell_widths(cells);
u = left_weight.*barrier(cells) + right_weight.*barrier(cells + 1);
image = charge./(16*pi*eps_r*eps0*positions*1e-9);
u_effective = u - image;
[top, top_index] = max(u_effective);
lowest = min(u_effective);
kappa_scale = sqrt(2*mass*electron_mass*charge)/hbar*1e-9;
prefactor = richardson*T^2/kT;
num_sub = numel(u_effective);

if isempty(floor_eV)
    coarse = linspace(max(deepest_eV, lowest), top, 200);
    excess = max(u_effective - coarse, 0);
    values = exp(-2*kappa_scale*sum(sqrt(excess).*lengths, 1)).*local_log_one_plus_exp(-coarse/kT);
    keep = find(values >= floor_tolerance*max(values));
    floor_energy = coarse(1);
    if ~isempty(keep)
        floor_energy = coarse(max(keep(1) - 1, 1));
    end
else
    floor_energy = floor_eV;
end
floor_energy = min(max(floor_energy, lowest), top);
energy_fractions = (0:num_energies - 1)/(num_energies - 1);
energies = floor_energy + energy_fractions*(top - floor_energy);
end_factor = ones(1, num_energies);
end_factor([1, end]) = 0.5;
bin_width = end_factor*(top - floor_energy)/(num_energies - 1);
excess = u_effective - energies;
forbidden = excess > 0;
root = sqrt(max(excess, 0));
transmission = exp(-2*kappa_scale*sum(root.*lengths, 1));

% exit point: the deepest crossing of U_eff from above E to below E
exit_cell = zeros(1, num_energies);
exit_weight = zeros(1, num_energies);
exit_sub = zeros(1, num_energies);
EFn_exit = NaN(1, num_energies);
for k = 1:num_energies
    i = find(forbidden(:, k), 1, 'last');
    if isempty(i) || i == num_sub
        continue
    end
    fraction = (u_effective(i) - energies(k))/(u_effective(i) - u_effective(i + 1));
    x_exit = positions(i) + fraction*(positions(i + 1) - positions(i));
    cell_index = find(x_nm <= x_exit, 1, 'last');
    cell_index = min(max(cell_index, 1), num_cells);
    weight = (x_exit - x_nm(cell_index))/(x_nm(cell_index + 1) - x_nm(cell_index));
    exit_cell(k) = cell_index;
    exit_weight(k) = weight;
    exit_sub(k) = i;
    EFn_exit(k) = (1 - weight)*EFn(cell_index) + weight*EFn(cell_index + 1);
end
has_exit = exit_cell > 0;
supply = zeros(1, num_energies);
supply(has_exit) = local_log_one_plus_exp(-energies(has_exit)/kT) - local_log_one_plus_exp((EFn_exit(has_exit) - energies(has_exit))/kT);
tau = D3RP_schottky_tunneling_exit_spread(conditions);
if tau > 0
    shares = D3RP_schottky_tunneling_exit_shares(x_nm, EFn, positions, lengths, u_effective, energies, kappa_scale, kT, tau, num_cells);
    supply = shares.supply_of_bins;
end
current = prefactor*transmission.*supply.*bin_width;
rate = current(:)/charge;

% share of each bin at each node, and at each face (bins that exit beyond it)
bins = find(has_exit);
exit_cells = exit_cell(bins);
weights = exit_weight(bins);
share = zeros(num_nodes, num_energies);
share(sub2ind(size(share), exit_cells, bins)) = 1 - weights;
share(sub2ind(size(share), exit_cells + 1, bins)) = weights;
face_share = zeros(num_cells, num_energies);
face_share(:, bins) = double((1:num_cells)' < exit_cells);
face_share(sub2ind(size(face_share), exit_cells, bins)) = weights;
source = struct();
source.generation = share*rate;
source.face_flux = face_share*rate;
if tau > 0
    % smooth exit: electrons per cm2 per s per unit supply, and at each exit
    scale = prefactor*transmission.*bin_width/charge;
    amount = scale(shares.bin)'.*shares.share.*shares.supply;
    source.generation = accumarray(shares.cell, amount.*(1 - shares.weight), [num_nodes, 1]) + accumarray(shares.cell + 1, amount.*shares.weight, [num_nodes, 1]);
    source.face_flux = local_face_sum(accumarray(shares.cell, amount, [num_cells, 1]), accumarray(shares.cell, amount.*shares.weight, [num_cells, 1]));
end
source.J_net_A_cm2 = sum(current);
% the metal-to-semiconductor part alone (no backflow)
source.J_forward_A_cm2 = sum(prefactor*transmission(bins).*local_log_one_plus_exp(-energies(bins)/kT).*bin_width(bins));
source.num_nodes = num_nodes;
source.floor_eV = floor_energy;
if ~need_derivatives
    return
end

% derivatives with respect to the barrier (b) and E_Fn (f) at nodes 1..m+1
left_spread = sparse(cells, (1:num_sub)', 1, num_nodes, num_sub);
right_spread = sparse(cells + 1, (1:num_sub)', 1, num_nodes, num_sub);
dtop_db = zeros(1, num_nodes);
dtop_db(cells(top_index)) = dtop_db(cells(top_index)) + left_weight(top_index);
dtop_db(cells(top_index) + 1) = dtop_db(cells(top_index) + 1) + right_weight(top_index);
dE_db = energy_fractions(:)*dtop_db;
dwidth_db = (end_factor(:)/(num_energies - 1))*dtop_db;
inverse_root = zeros(num_sub, num_energies);
inverse_root(forbidden) = lengths(mod(find(forbidden) - 1, num_sub) + 1)./root(forbidden);
dX_db = kappa_scale*((left_spread*(inverse_root.*left_weight))' + (right_spread*(inverse_root.*right_weight))' - sum(inverse_root, 1)'.*dE_db);
dP_db = -transmission(:).*dX_db;
if tau > 0
    dscale_db = prefactor*(dP_db.*bin_width(:) + transmission(:).*dwidth_db)/charge;
    [source.dgeneration_db, source.dgeneration_df, source.dface_flux_db, source.dface_flux_df] = local_spread_derivatives(shares, scale, amount, dscale_db, dtop_db, inverse_root, kappa_scale, cells, left_weight, right_weight, u_effective, positions, energies, energy_fractions, x_nm, kT, num_nodes, num_cells, sub_points);
    return
end
dS_db = zeros(num_energies, num_nodes);
dS_df = zeros(num_energies, num_nodes);
dweight_db = zeros(num_energies, num_nodes);
for k = bins
    i = exit_sub(k);
    cell_index = exit_cell(k);
    du_i = zeros(1, num_nodes);
    du_i(cells(i)) = du_i(cells(i)) + left_weight(i);
    du_i(cells(i) + 1) = du_i(cells(i) + 1) + right_weight(i);
    du_next = zeros(1, num_nodes);
    du_next(cells(i + 1)) = du_next(cells(i + 1)) + left_weight(i + 1);
    du_next(cells(i + 1) + 1) = du_next(cells(i + 1) + 1) + right_weight(i + 1);
    drop = u_effective(i) - u_effective(i + 1);
    dfraction = ((du_i - dE_db(k, :))*drop - (u_effective(i) - energies(k))*(du_i - du_next))/drop^2;
    dweight_db(k, :) = dfraction*(positions(i + 1) - positions(i))/(x_nm(cell_index + 1) - x_nm(cell_index));
    dEFn_exit_db = (EFn(cell_index + 1) - EFn(cell_index))*dweight_db(k, :);
    dEFn_exit_df = zeros(1, num_nodes);
    dEFn_exit_df(cell_index) = 1 - exit_weight(k);
    dEFn_exit_df(cell_index + 1) = exit_weight(k);
    back = local_sigmoid((EFn_exit(k) - energies(k))/kT);
    forward = local_sigmoid(-energies(k)/kT);
    dS_db(k, :) = (-forward*dE_db(k, :) - back*(dEFn_exit_db - dE_db(k, :)))/kT;
    dS_df(k, :) = -back*dEFn_exit_df/kT;
end
dcurrent_db = prefactor*(dP_db.*(supply(:).*bin_width(:)) + (transmission(:).*bin_width(:)).*dS_db + (transmission(:).*supply(:)).*dwidth_db);
dcurrent_df = prefactor*(transmission(:).*bin_width(:)).*dS_df;
drate_db = dcurrent_db/charge;
drate_df = dcurrent_df/charge;
% the exit-weight change moves each bin's electrons between its two nodes
moved = rate(bins).*dweight_db(bins, :);
cell_matrix = sparse(exit_cells, 1:numel(bins), 1, num_nodes, numel(bins));
next_matrix = sparse(exit_cells + 1, 1:numel(bins), 1, num_nodes, numel(bins));
face_matrix = sparse(exit_cells, 1:numel(bins), 1, num_cells, numel(bins));
source.dgeneration_db = share*drate_db - cell_matrix*moved + next_matrix*moved;
source.dgeneration_df = share*drate_df;
source.dface_flux_db = face_share*drate_db + face_matrix*moved;
source.dface_flux_df = face_share*drate_df;
end


function [dgeneration_db, dgeneration_df, dface_flux_db, dface_flux_df] = local_spread_derivatives(shares, scale, amount, dscale_db, dtop_db, inverse_root, kappa_scale, cells, left_weight, right_weight, u_effective, positions, energies, energy_fractions, x_nm, kT, num_nodes, num_cells, sub_points)
% Derivatives of the smooth-exit source: every derivative of an exit's
% amount is put into the generation, the face flux beyond the exit's cell
% and the face flux at its cell by the pattern of the exit (pattern) and,
% for the moved exit point, by moved_pattern.
tau = shares.tau;
num_energies = numel(energies);
num_sub = numel(u_effective);
rows_all = 3*num_nodes;
k = shares.bin;
t = shares.sub;
n = numel(k);
e = (1:n)';
share = shares.share;
cell_index = shares.cell;
weight = shares.weight;
supply = shares.supply;
c_t = cells(t);
pattern = sparse([cell_index; cell_index + 1; num_nodes + cell_index; 2*num_nodes + cell_index], [e; e; e; e], [1 - weight; weight; ones(n, 1); weight], rows_all, n);
moved_pattern = sparse([cell_index; cell_index + 1; 2*num_nodes + cell_index], [e; e; e], [-ones(n, 1); ones(n, 1); ones(n, 1)], rows_all, n);
% per bin: kappa dx/sqrt(U - E) at every sub-point, its node sums and its
% sums beyond each sub-point (all of them, and within its own cell)
kir = kappa_scale*inverse_root;
kir_left = kir.*left_weight;
kir_right = kir.*right_weight;
left_cells = reshape(sum(reshape(kir_left, sub_points, num_cells, num_energies), 1), num_cells, num_energies);
right_cells = reshape(sum(reshape(kir_right, sub_points, num_cells, num_energies), 1), num_cells, num_energies);
node_sum = zeros(num_nodes, num_energies);
node_sum(1:num_cells, :) = left_cells;
node_sum(2:num_nodes, :) = node_sum(2:num_nodes, :) + right_cells;
node_sum = node_sum';
kir_total = sum(kir, 1)';
kir_beyond = flipud(cumsum(flipud(kir), 1)) - kir;
left_beyond = local_beyond_in_cell(kir_left, sub_points, num_cells, num_energies);
right_beyond = local_beyond_in_cell(kir_right, sub_points, num_cells, num_energies);
left_in_cell = [left_cells; zeros(1, num_energies)];
index = t + (k - 1)*num_sub;
total = shares.total_theta(k)';
share_beta = exp(-(shares.beyond(index) + shares.theta(index))/tau)./(tau*(-expm1(-total/tau)));
gamma = 1./(tau*expm1(total/tau));
fraction = energy_fractions(k)';
bin_energies = energies(k)';
back = local_sigmoid((shares.EFn_eV - bin_energies)/kT);
forward = local_sigmoid(-bin_energies/kT);
scale_k = scale(k)';
m = scale_k.*supply;
% through the bin's transmission and width
result_b = pattern*sparse(e, k, share.*supply, n, num_energies)*dscale_db;
% through the shares: d share = -(share/tau) d R_t + share beta d theta_t - gamma share d Theta
s = -m.*share/tau;
ahead = c_t + 2;
inside = ahead <= num_nodes;
masked = pattern*sparse(e(inside), k(inside) + num_energies*(ahead(inside) - 1), s(inside), n, num_energies*num_nodes);
masked = cumsum(reshape(full(masked), rows_all, num_energies, num_nodes), 3);
result_b = result_b + reshape(sum(masked.*reshape(node_sum, 1, num_energies, num_nodes), 2), rows_all, num_nodes);
partial = sparse([e; e; e; e], [c_t; c_t + 1; c_t; c_t + 1], [s.*left_beyond(index); s.*(right_beyond(index) + left_in_cell(c_t + 1 + (k - 1)*(num_cells + 1))); m.*share_beta.*kir_left(index); m.*share_beta.*kir_right(index)], n, num_nodes);
result_b = result_b + pattern*partial;
result_b = result_b + pattern*sparse(e, k, -m.*gamma.*share, n, num_energies)*node_sum;
at_top = fraction.*(m.*share/tau.*kir_beyond(index) - m.*share_beta.*kir(index) + m.*gamma.*share.*kir_total(k));
% through the supply: the energy (with the barrier top) and E_Fn at the exit
at_top = at_top + scale_k.*share.*(back - forward).*fraction/kT;
result_f = pattern*sparse([e; e], [cell_index; cell_index + 1], [-scale_k.*share.*back.*(1 - weight)/kT; -scale_k.*share.*back.*weight/kT], n, num_nodes);
% through the exit point of the turning points (the others are fixed)
turn = find(shares.turning);
if ~isempty(turn)
    i = t(turn);
    turn_energies = bin_energies(turn);
    q = u_effective(i) - turn_energies;
    lower = turn_energies - u_effective(i + 1);
    drop = u_effective(i) - u_effective(i + 1);
    geometry = (positions(i + 1) - positions(i))./(x_nm(cell_index(turn) + 1) - x_nm(cell_index(turn)))./drop.^2;
    weight_change = sparse([turn; turn; turn; turn], [cells(i); cells(i) + 1; cells(i + 1); cells(i + 1) + 1], [geometry.*lower.*left_weight(i); geometry.*lower.*right_weight(i); geometry.*q.*left_weight(i + 1); geometry.*q.*right_weight(i + 1)], n, num_nodes);
    top_change = zeros(n, 1);
    top_change(turn) = -geometry.*drop.*fraction(turn);
    weight_change = weight_change + sparse(top_change)*sparse(dtop_db);
    supply_factor = zeros(n, 1);
    supply_factor(turn) = -scale_k(turn).*share(turn).*back(turn).*shares.EFn_step(turn)/kT;
    moved_factor = zeros(n, 1);
    moved_factor(turn) = amount(turn);
    result_b = result_b + pattern*spdiags(supply_factor, 0, n, n)*weight_change + moved_pattern*spdiags(moved_factor, 0, n, n)*weight_change;
end
result_b = full(result_b) + full(pattern*at_top)*dtop_db;
result_f = full(result_f);
dgeneration_db = result_b(1:num_nodes, :);
dgeneration_df = result_f(1:num_nodes, :);
dface_flux_db = local_face_sum(result_b(num_nodes + (1:num_cells), :), result_b(2*num_nodes + (1:num_cells), :));
dface_flux_df = local_face_sum(result_f(num_nodes + (1:num_cells), :), result_f(2*num_nodes + (1:num_cells), :));
end


function values_beyond = local_beyond_in_cell(values, sub_points, num_cells, num_energies)
% the sum of the values beyond each sub-point within its own cell
by_cell = reshape(values, sub_points, num_cells, num_energies);
values_beyond = reshape(flip(cumsum(flip(by_cell, 1), 1), 1) - by_cell, sub_points*num_cells, num_energies);
end


function flux = local_face_sum(by_cell, at_cell)
% flux across face j: what leaves in the cells beyond j, plus at_cell(j)
flux = flipud(cumsum(flipud(by_cell), 1)) - by_cell + at_cell;
end


function y = local_log_one_plus_exp(z)
y = max(z, 0) + log1p(exp(-abs(z)));
end


function y = local_sigmoid(z)
% 1/(1 + exp(-z)), with full relative precision far into either tail
y = exp(-local_log_one_plus_exp(-z));
end
