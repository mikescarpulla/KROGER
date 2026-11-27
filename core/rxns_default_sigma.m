function [sigma_n, sigma_p] = rxns_default_sigma(q)
% Default SRH capture cross sections (cm2) by Coulomb character.
%   sigma_n(q): electron capture by a center in charge state q  (q -> q-1)
%   sigma_p(q): hole capture by a center in charge state q      (q -> q+1)
% attractive center: 1e-14, neutral: 1e-15, repulsive: 1e-17*100^-(|q|-1)
% These are PLACEHOLDERS - replace with measured / computed values.
q = q(:);
sigma_n = 1e-15*ones(size(q));
sigma_p = 1e-15*ones(size(q));
pos = q > 0;
neg = q < 0;
sigma_n(pos) = 1e-14;
sigma_n(neg) = 1e-17*100.^(-(abs(q(neg)) - 1));
sigma_p(neg) = 1e-14;
sigma_p(pos) = 1e-17*100.^(-(abs(q(pos)) - 1));
end
