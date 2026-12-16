function [gamma, dgamma, dgammaDdepth] = D3RP_hurkx_gamma_with_depth(depth_eV, field_V_cm, mass, kT)
% The Hurkx field enhancement Gamma (D3RP_hurkx_gamma.m) for a level depth
% that may differ from node to node, with dGamma/dF (per V/cm) and
% dGamma/d depth (per eV):
%   Gamma = int_0^{dE/kT} exp(u - K u^{3/2}) du,
%   K = (4/3) sqrt(2 m (kT)^3)/(q hbar |F|),
%   dGamma/d dE = exp(U - K U^{3/2})/kT, U = dE/kT
%   depth_eV    dE (eV): one value, or one per field
%   field_V_cm  the fields (V/cm, any shape; Gamma = 0 at |F| <= 1 V/cm
%               or dE <= 0)
%   mass        the tunneling mass / m0
%   kT          eV
% Composite Simpson rule with 1600 intervals in s, u = (dE/kT) s^2.
% pyKROGER: pykroger.d3rp.trap_tunneling.hurkx_gamma_with_depth
si = D3RP_si_constants();
charge = si.elementary_charge_C;
hbar = si.reduced_planck_J_s;
electron_mass = si.electron_mass_kg;
intervals = 1600;
smallestField = 1;
field = abs(reshape(field_V_cm, 1, []));
depth = reshape(depth_eV, 1, []);
if isscalar(depth)
    depth = depth*ones(size(field));
end
gamma = zeros(size(field));
dgamma = zeros(size(field));
dgammaDdepth = zeros(size(field));
on = field > smallestField & depth > 0;
if any(on)
    upper = depth(on)/kT;
    s = (0:intervals)'/intervals;
    u = s.^2*upper;
    simpson = ones(intervals + 1, 1);
    simpson(2:2:intervals) = 4;
    simpson(3:2:intervals - 1) = 2;
    weights = (2*s.*simpson/(3*intervals))*upper;
    kTJoule = kT*charge;
    K = 4/3*sqrt(2*mass*electron_mass*kTJoule^3)./(charge*hbar*field(on)*100);
    integrand = exp(u - u.^1.5.*K);
    gamma(on) = sum(integrand.*weights, 1);
    dgamma(on) = (K./field(on)).*sum(integrand.*u.^1.5.*weights, 1);
    dgammaDdepth(on) = integrand(end, :)/kT;
end
gamma = reshape(gamma, size(field_V_cm));
dgamma = reshape(dgamma, size(field_V_cm));
dgammaDdepth = reshape(dgammaDdepth, size(field_V_cm));
end
