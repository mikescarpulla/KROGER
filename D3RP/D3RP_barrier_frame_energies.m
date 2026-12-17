function [band, quasiFermi] = D3RP_barrier_frame_energies(barrier, model, phi, metalEF, kT, vR, lnc, del)
% The barrier b = s (E_band - kT phi - E_F(metal)) at the nodes in frame
% order (a row) and, with lnc and del (ln c and the degeneracy term of every
% species at every node), the carrier's quasi-Fermi level s (E_F,carrier -
% E_F(metal)).  vR enters at the right contact only (E_F(metal) + kT vR).
% pyKROGER: pykroger.d3rp.barrier.frame_energies
k = barrier.carrier_index;
s = barrier.species;
sgn = barrier.sign;
if strcmp(barrier.side, 'left')
    metal = metalEF;
else
    metal = metalEF + kT*vR;
end
phi = reshape(phi, 1, []);
order = D3RP_barrier_frame_nodes(barrier, numel(phi));
% the carrier's level at every node (position-dependent bands, D3RP_band_profile.m)
levels = D3RP_node_carrier_energies(model);
level = levels(k, :);
band = sgn*(level - metal - kT*phi);
band = band(order);
quasiFermi = [];
if nargin > 6 && ~isempty(lnc)
    quasiFermi = sgn*(level - kT*phi + model.car_sgn(k)*kT*(lnc(s, :) - D3RP_node_lnN(model, s) + del(s, :)) - metal);
    quasiFermi = quasiFermi(order);
end
end
