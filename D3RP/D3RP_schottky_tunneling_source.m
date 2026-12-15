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


function y = local_log_one_plus_exp(z)
y = max(z, 0) + log1p(exp(-abs(z)));
end


function y = local_sigmoid(z)
% 1/(1 + exp(-z)), with full relative precision far into either tail
y = exp(-local_log_one_plus_exp(-z));
end
