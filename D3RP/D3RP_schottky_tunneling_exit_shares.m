function shares = D3RP_schottky_tunneling_exit_shares(x_nm, EFn, positions, lengths, u_effective, energies, kappa_scale, kT, tau, num_cells)
% The smooth tunneling exit (conditions.schottky_tunneling_exit_spread = tau
% > 0): the shares of every energy bin that leave the barrier at each of its
% forbidden sub-points, with their exit points and supplies.
% The exit point x_t(E) of D3RP_schottky_tunneling_net.m is the deepest
% turning point, and it jumps when a second hump of the barrier deeper in
% rises through E, so the source term and the solver's equations jump with
% it and Newton can cycle between the two sides.  With tau the electrons of
% a bin leave from every forbidden sub-point t, with the share
%   w_t = exp(-R_t/tau) (1 - exp(-theta_t/tau))/(1 - exp(-Theta/tau)),
% theta_t = 2 kappa_t dx_t its part of the WKB exponent, R_t the sum of
% theta beyond t (deeper in) and Theta = -ln P the whole exponent: the
% shares add to one and almost all of them sit at the deepest turning point
% once the exponent beyond the other sub-points is several tau.  A
% sub-point leaves at the turning point when the next one is allowed and at
% the next sub-point otherwise, so every share and exit point is continuous
% in the barrier.  Each share sees E_Fn at its own exit.  Bins whose last
% sub-point is still forbidden have no exit, as without the spread.
%   x_nm, EFn         node positions (nm, column) and E_Fn - E_F(metal) (eV)
%   positions, lengths, u_effective  the sub-points (columns)
%   energies          the bin energies (row)
%   kappa_scale, kT   sqrt(2 m q)/hbar (1/(nm sqrt(eV))) and kB T (eV)
%   tau               the spread (> 0)
%   num_cells         the cells within the tunneling depth
% Returns a struct over the exits, ordered by bin and then by sub-point:
% bin, sub, share, turning (the exit is a turning point), x_nm, cell,
% weight (of the cell's right node), EFn_eV, EFn_step (E_Fn across the
% cell), supply, and per bin and sub-point theta, beyond (R) and
% total_theta (per bin), and supply_of_bins (sum over each bin of share x
% supply).
% pyKROGER: pykroger.d3rp.schottky_tunneling._tunneling_core (spread)
num_sub = numel(u_effective);
num_energies = numel(energies);
excess = u_effective - energies;
forbidden = excess > 0;
root = sqrt(max(excess, 0));
theta = 2*kappa_scale*root.*lengths;
total_theta = sum(theta, 1);
beyond = flipud(cumsum(flipud(theta), 1)) - theta;
has_exit = any(forbidden, 1) & ~forbidden(num_sub, :);
candidate = forbidden & has_exit;
candidate(num_sub, :) = false;
[sub, bin] = find(candidate);
index = sub + (bin - 1)*num_sub;
normal = -expm1(-total_theta(bin)'/tau);
share = exp(-beyond(index)/tau).*(-expm1(-theta(index)/tau))./normal;
following = sub + 1;
turning = ~forbidden(following + (bin - 1)*num_sub);
fraction = ones(numel(bin), 1);
drop = u_effective(sub(turning)) - u_effective(following(turning));
fraction(turning) = (u_effective(sub(turning)) - energies(bin(turning))')./drop;
x_exit = positions(sub) + fraction.*(positions(following) - positions(sub));
cell_index = zeros(numel(bin), 1);
for e = 1:numel(bin)
    cell_index(e) = find(x_nm <= x_exit(e), 1, 'last');
end
cell_index = min(max(cell_index, 1), num_cells);
weight = (x_exit - x_nm(cell_index))./(x_nm(cell_index + 1) - x_nm(cell_index));
EFn_exit = (1 - weight).*EFn(cell_index) + weight.*EFn(cell_index + 1);
bin_energies = energies(bin)';
supply = local_log_one_plus_exp(-bin_energies/kT) - local_log_one_plus_exp((EFn_exit - bin_energies)/kT);
shares = struct();
shares.tau = tau;
shares.bin = bin;
shares.sub = sub;
shares.share = share;
shares.turning = turning;
shares.x_nm = x_exit;
shares.cell = cell_index;
shares.weight = weight;
shares.EFn_eV = EFn_exit;
shares.EFn_step = EFn(cell_index + 1) - EFn(cell_index);
shares.supply = supply;
shares.theta = theta;
shares.beyond = beyond;
shares.total_theta = total_theta;
shares.supply_of_bins = accumarray(bin, share.*supply, [num_energies, 1])';
end


function y = local_log_one_plus_exp(z)
y = max(z, 0) + log1p(exp(-abs(z)));
end
