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
[gamma, dgamma] = D3RP_hurkx_gamma_with_depth(depth_eV, field_V_cm, mass, kT);
end
