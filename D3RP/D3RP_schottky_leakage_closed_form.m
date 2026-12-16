function [J_TE, J_TFE] = D3RP_schottky_leakage_closed_form(field_V_cm, barrier_eV, T, conditions, constants)
% Closed-form unified TE-TFE reverse leakage current densities (A/cm2) of
% W. Li, D. Jena and H. G. Xing, J. Appl. Phys. 131, 015702 (2022),
% https://doi.org/10.1063/5.0070668, Eqs. 1-9, for a triangular barrier of
% height barrier_eV (without image-force lowering) and surface field
% field_V_cm, with the compact barrier-shape parameter beta of their Table II.
% theta is taken as the dimensionless factor (1 - beta dphi/phi_B) /
% (1 - (1 - beta) dphi/phi_B), which is 1 without image force (the extracted
% text of their Eq. 3 is not dimensionless).  Valid below about
% E0 sqrt(e phi_B / kT) (their Eq. 15).  The check for D3RP_schottky_leakage.m.
% conditions.schottky_tunneling_mass, schottky_ifl_eps_r and
% schottky_richardson_A_cm2K2 set the material.
% Python twin: pyKROGER_v2.0/src/pykroger/d3rp/schottky.py
% constants (optional; D3RP_barrier_carrier_constants.m): the mass, eps_r
% and Richardson constant of a barrier's carrier, in place of the electron
% values of conditions.
si = D3RP_si_constants();
charge = si.elementary_charge_C;
hbar = si.reduced_planck_J_s;
electron_mass = si.electron_mass_kg;
eps0 = si.vacuum_permittivity_F_m;
boltzmann_eV = si.boltzmann_eV_K;
if nargin < 5
    constants = [];
end
[mass, eps_r, richardson] = D3RP_barrier_constant_values(conditions, constants);
% no closed form when the barrier is gone (barrier_eV <= 0)
if ~(barrier_eV > 0)
    J_TE = NaN(size(field_V_cm));
    J_TFE = NaN(size(field_V_cm));
    return
end
kT = boltzmann_eV*T;
field = abs(field_V_cm)*100;
phi = barrier_eV;
dphi = sqrt(charge*field/(4*pi*eps_r*eps0));
a = 0.7519*phi^(-0.4214)*exp(-0.0456*log(phi)^2);
b = -0.2719 - 0.0059*phi - 0.0011*phi^2;
c = -0.0233 + 0.0023*phi;
beta = min(a*eps_r^b*exp(c*log(eps_r)^2)*(mass/0.3)^0.1724, 1);
gamma = beta*phi./(phi - (1 - beta)*dphi);
theta = (1 - beta*dphi/phi)./(1 - (1 - beta)*dphi/phi);
field_scale = 2*sqrt(2*mass*electron_mass)*(kT*charge)^1.5/(charge*hbar);
saturation = richardson*T^2*exp(-phi/kT);
J_TE = saturation*exp(dphi/kT);
ratio = theta.*field/field_scale;
J_TFE = saturation*exp(gamma.*dphi/kT)*2/sqrt(pi).*ratio.*exp(ratio.^2/3).*(1 - 0.5*erfc(ratio/2));
end
