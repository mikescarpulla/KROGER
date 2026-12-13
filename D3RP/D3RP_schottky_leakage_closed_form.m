function [J_TE, J_TFE] = D3RP_schottky_leakage_closed_form(field_V_cm, barrier_eV, T, conditions)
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
charge = 1.602176634e-19;
hbar = 1.054571817e-34;
electron_mass = 9.1093837015e-31;
eps0 = 8.8541878128e-12;
boltzmann_eV = 8.617333262e-5;
mass = conditions.schottky_tunneling_mass;
eps_r = conditions.schottky_ifl_eps_r;
richardson = conditions.schottky_richardson_A_cm2K2;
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
