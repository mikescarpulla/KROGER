function [J_total, J_over, J_tunnel] = D3RP_schottky_leakage(x_um, barrier_eV, T, conditions, depth_nm, energy_floor_eV, num_energies, step_nm)
% Reverse leakage current density (A/cm2, electrons from the metal into the
% semiconductor) through the Schottky barrier U(x) = E_c(x) - E_F(metal) (eV)
% given at the depths x_um (um, x = 0 at the metal): thermionic emission
% over the barrier plus WKB tunneling through it, with image-force lowering
% -q/(16 pi eps_r eps0 x),
%     J = (A* T / kB) * int dE  P(E) ln(1 + exp(-E/kT)),
% E from the metal Fermi level, P = 1 above the barrier top and
% exp(-2 int sqrt(2 m_t (U - E))/hbar dx) below it; backflow from the
% semiconductor is neglected (reverse bias).  This is the numerical reference
% model of W. Li, D. Jena and H. G. Xing, J. Appl. Phys. 131, 015702 (2022),
% https://doi.org/10.1063/5.0070668, applied to the barrier the solver
% computed, so a charge layer near the contact that narrows the barrier
% enters directly.  D3RP_schottky_leakage_closed_form.m is their closed-form
% unified TE-TFE model for a triangular barrier (the check).
% conditions.schottky_tunneling_mass (m_t/m0), schottky_ifl_eps_r (eps_r of
% the image force) and schottky_richardson_A_cm2K2 (A*) set the material.
% Optional: depth_nm (200; the barrier is interpolated onto a step_nm grid to
% this depth), energy_floor_eV (-0.6; or the lowest U in that depth),
% num_energies (400), step_nm (0.01).
% Python twin: pyKROGER_v2.0/src/pykroger/d3rp/schottky.py
if nargin < 5
    depth_nm = 200;
end
if nargin < 6
    energy_floor_eV = -0.6;
end
if nargin < 7
    num_energies = 400;
end
if nargin < 8
    step_nm = 0.01;
end
charge = 1.602176634e-19;
hbar = 1.054571817e-34;
electron_mass = 9.1093837015e-31;
eps0 = 8.8541878128e-12;
boltzmann_eV = 8.617333262e-5;
mass = conditions.schottky_tunneling_mass;
eps_r = conditions.schottky_ifl_eps_r;
richardson = conditions.schottky_richardson_A_cm2K2;
kT = boltzmann_eV*T;
x_nodes = x_um(:)*1e3;
u_nodes = barrier_eV(:);
depth = min(depth_nm, x_nodes(end));
x = (step_nm/2:step_nm:depth)';
u = interp1(x_nodes, u_nodes, x, 'linear');
image = charge./(16*pi*eps_r*eps0*x*1e-9);
u_effective = u - image;
top = max(u_effective);
floor_energy = max(energy_floor_eV, min(u_effective));
energies = linspace(floor_energy, top, num_energies);
kappa_scale = sqrt(2*mass*electron_mass*charge)/hbar*1e-9;
excess = max(u_effective - energies, 0);
exponent = 2*kappa_scale*sum(sqrt(excess), 1)*step_nm;
probability = exp(-exponent);
supply = local_log_one_plus_exp(-energies/kT);
prefactor = richardson*T^2/kT;
J_tunnel = trapz(energies, prefactor*probability.*supply);
J_over = prefactor*kT*local_supply_integral(top/kT);
J_total = J_over + J_tunnel;
end

function y = local_log_one_plus_exp(z)
% ln(1 + exp(z)) without overflow
y = max(z, 0) + log1p(exp(-abs(z)));
end

function s = local_supply_integral(a)
% int_a^inf ln(1 + exp(-t)) dt
if a > 0
    k = 1:59;
    s = sum((-1).^(k + 1).*exp(-k*a)./k.^2);
    return
end
t = linspace(a, 40, 4001);
s = trapz(t, local_log_one_plus_exp(-t));
end
