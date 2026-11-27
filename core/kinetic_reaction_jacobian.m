function [vRR, vMt] = kinetic_reaction_jacobian(rx, Ef, Eb, rate, sR, ddelcar)
% Jacobian values of the species production rates Rp = S*rate w.r.t. the
% log concentrations, in the triplet layout of kinetic_network (rx.tri):
%   dRp(tri.i)/dln c(tri.k) = vRR   (one row per triplet, one column per point)
% ddelcar (K x J) = d(delta)/d(ln c) of the carriers (Pauli/site-exclusion
% terms).  For mediated diffusion-limited reactions (rx.mt):
%   dRp(mt.i)/dc(mt.m) = vMt
J = size(Ef, 2);
tri = rx.tri;
Eall = [Ef; Eb];
MM = [ones(1, J); ddelcar];
vRR = tri.coef.*Eall(tri.rowE, :).*MM(tri.mult + 1, :);
vMt = [];
hasMedR = rx.nmed > 0;
if hasMedR
    mt = rx.mt;
    vMt = mt.coef.*rate(mt.r, :)./sR(mt.rm, :);
end
end
