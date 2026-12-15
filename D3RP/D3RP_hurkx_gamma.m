function [gamma, dgamma] = D3RP_hurkx_gamma(depth_eV, field_V_cm, mass, kT)
% The field enhancement Gamma of the emission and capture of a trap (Hurkx,
% Klaassen and Knuvers, IEEE Trans. Electron Devices 39, 331 (1992),
% https://doi.org/10.1109/16.121690) and dGamma/dF (per V/cm):
%   Gamma = int_0^{dE/kT} exp(u - K u^{3/2}) du,
%   K = (4/3) sqrt(2 m (kT)^3)/(q hbar |F|)
%   depth_eV    dE, the depth of the level from the carrier's band (eV)
%   field_V_cm  the fields (V/cm, any shape; Gamma = 0 at |F| <= 1 V/cm)
%   mass        the tunneling mass / m0
%   kT          eV
% The integral is a composite Simpson rule with 1600 intervals in s, where
% u = (dE/kT) s^2 (the points close together near u = 0, where the
% integrand peaks at low field).
% pyKROGER: pykroger.d3rp.trap_tunneling.hurkx_gamma
si = D3RP_si_constants();
charge = si.elementary_charge_C;
hbar = si.reduced_planck_J_s;
electron_mass = si.electron_mass_kg;
intervals = 1600;
smallestField = 1;
field = abs(reshape(field_V_cm, 1, []));
gamma = zeros(size(field));
dgamma = zeros(size(field));
upper = depth_eV/kT;
if ~(upper > 0)
    return
end
s = (0:intervals)'/intervals;
u = upper*s.^2;
simpson = ones(intervals + 1, 1);
simpson(2:2:intervals) = 4;
simpson(3:2:intervals - 1) = 2;
weights = 2*upper*s.*simpson/(3*intervals);
on = field > smallestField;
kTJoule = kT*charge;
K = 4/3*sqrt(2*mass*electron_mass*kTJoule^3)./(charge*hbar*field(on)*100);
integrand = exp(u - u.^1.5*K);
gamma(on) = weights'*integrand;
dgamma(on) = (K./field(on)).*(weights'*(integrand.*u.^1.5));
gamma = reshape(gamma, size(field_V_cm));
dgamma = reshape(dgamma, size(field_V_cm));
end
