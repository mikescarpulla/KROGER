function [J_total, J_over, J_tunnel, J_FE] = D3RP_schottky_leakage(x_um, barrier_eV, T, conditions, depth_nm, energy_floor_eV, num_energies, step_nm, constants)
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
% enters directly.  It covers thermionic emission (TE), thermionic-field
% emission (TFE) and field emission (FE, electrons from below the metal Fermi
% level, E < 0) alike; J_FE is the part of J_tunnel from E < 0.
% D3RP_schottky_leakage_closed_form.m (Li-Jena-Xing TE-TFE) and
% D3RP_schottky_field_emission_closed_form.m (Murphy-Good FE) are the
% closed-form checks for a triangular barrier.
% conditions.schottky_tunneling_mass (m_t/m0), schottky_ifl_eps_r (eps_r of
% the image force) and schottky_richardson_A_cm2K2 (A*) set the material.
% Optional: depth_nm (200; the barrier is interpolated onto a step_nm grid to
% this depth), energy_floor_eV ([]: for each barrier, the energy below which
% the integrand stays under 1e-9 of its peak, searched down to -20 eV; a
% number fixes it; never below the lowest U in the depth), num_energies (400),
% step_nm (0.01).
% Python twin: pyKROGER_v2.0/src/pykroger/d3rp/schottky.py
% constants (optional; D3RP_barrier_carrier_constants.m): the mass, eps_r
% and Richardson constant of a barrier's carrier, in place of the electron
% values of conditions.
if nargin < 5 || isempty(depth_nm)
    depth_nm = 200;
end
if nargin < 6
    energy_floor_eV = [];
end
if nargin < 7 || isempty(num_energies)
    num_energies = 400;
end
if nargin < 8 || isempty(step_nm)
    step_nm = 0.01;
end
si = D3RP_si_constants();
charge = si.elementary_charge_C;
hbar = si.reduced_planck_J_s;
electron_mass = si.electron_mass_kg;
eps0 = si.vacuum_permittivity_F_m;
boltzmann_eV = si.boltzmann_eV_K;
if nargin < 9
    constants = [];
end
[mass, eps_r, richardson] = D3RP_barrier_constant_values(conditions, constants);
kT = boltzmann_eV*T;
x_nodes = x_um(:)*1e3;
u_nodes = barrier_eV(:);
depth = min(depth_nm, x_nodes(end));
x = (step_nm/2:step_nm:depth)';
u = interp1(x_nodes, u_nodes, x, 'linear');
image = charge./(16*pi*eps_r*eps0*x*1e-9);
u_effective = u - image;
top = max(u_effective);
lowest = min(u_effective);
kappa_scale = sqrt(2*mass*electron_mass*charge)/hbar*1e-9;
prefactor = richardson*T^2/kT;
if isempty(energy_floor_eV)
    % coarse search for where the integrand falls below 1e-9 of its peak
    floor_tolerance = 1e-9;
    deepest_eV = -20;
    coarse = linspace(max(deepest_eV, lowest), top, 200);
    values = local_integrand(coarse, u_effective, kappa_scale, step_nm, kT, prefactor);
    keep = find(values >= floor_tolerance*max(values));
    floor_energy = coarse(1);
    if ~isempty(keep)
        floor_energy = coarse(max(keep(1) - 1, 1));
    end
else
    floor_energy = energy_floor_eV;
end
floor_energy = max(floor_energy, lowest);
energies = linspace(floor_energy, top, num_energies);
values = local_integrand(energies, u_effective, kappa_scale, step_nm, kT, prefactor);
J_tunnel = trapz(energies, values);
below = energies <= 0;
J_FE = 0;
if sum(below) >= 2
    energies_fe = energies(below);
    if energies_fe(end) < 0
        energies_fe = [energies_fe, 0];
    end
    J_FE = trapz(energies_fe, interp1(energies, values, energies_fe, 'linear'));
end
J_over = prefactor*kT*local_supply_integral(top/kT);
J_total = J_over + J_tunnel;
end

function values = local_integrand(energies, u_effective, kappa_scale, step_nm, kT, prefactor)
% A* T / kB * P(E) ln(1 + exp(-E/kT)); only the classically forbidden part of
% the barrier between the turning points enters the tunneling exponent
excess = max(u_effective - energies, 0);
exponent = 2*kappa_scale*sum(sqrt(excess), 1)*step_nm;
supply = local_log_one_plus_exp(-energies/kT);
values = prefactor*exp(-exponent).*supply;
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
