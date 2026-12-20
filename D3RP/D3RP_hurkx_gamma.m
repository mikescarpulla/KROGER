function [gamma, dgamma] = D3RP_hurkx_gamma(depth_eV, field_V_cm, mass, kT)
% The field enhancement Gamma of the emission and capture of a trap (Hurkx,
% Klaassen and Knuvers, IEEE Trans. Electron Devices 39, 331 (1992),
% https://doi.org/10.1109/16.121690) and dGamma/dF (per V/cm):
%   Gamma = int_0^{dE/kT} exp(u - K u^{3/2}) du,
%   K = (4/3) sqrt(2 m (kT)^3)/(q hbar |F|)
%   depth_eV    dE, the depth of the level from the carrier's band (eV)
%   field_V_cm  the fields (V/cm, any shape; they enter as F_eff,
%               D3RP_smooth_field.m)
%   mass        the tunneling mass / m0
%   kT          eV
% The integral is taken where the integrand lives
% (D3RP_hurkx_gamma_with_depth.m): 8 panels of 16-point Gauss-Legendre
% around the maximum of u - K u^{3/2}, relative error below 1e-13.
% pyKROGER: pykroger.d3rp.trap_tunneling.hurkx_gamma
[gamma, dgamma] = D3RP_hurkx_gamma_with_depth(depth_eV, field_V_cm, mass, kT);
end
