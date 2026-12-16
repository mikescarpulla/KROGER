function J_FE = D3RP_schottky_field_emission_closed_form(field_V_cm, barrier_eV, T, conditions, max_ckT, constants)
% Field-emission reverse current density (A/cm2) through a Schottky-Nordheim
% barrier (triangular, height barrier_eV without image-force lowering,
% surface field field_V_cm, rounded by the image force): the Murphy-Good
% expression (E. L. Murphy, R. H. Good, Phys. Rev. 102, 1464 (1956),
% https://doi.org/10.1103/PhysRev.102.1464; after R. H. Fowler, L. Nordheim,
% Proc. R. Soc. A 119, 173 (1928), https://doi.org/10.1098/rspa.1928.0091)
% with the supply function and masses of D3RP_schottky_leakage.m and
% R. G. Forbes' approximations of the barrier functions (Appl. Phys. Lett.
% 89, 113122 (2006), https://doi.org/10.1063/1.2354582):
%     J_FE = (A*/kB^2) exp(-b v(f)) / c^2 * pi c kT / sin(pi c kT)
%     b = 4 sqrt(2 m) phi^(3/2) / (3 hbar q F)
%     c = 2 sqrt(2 m phi) t(f) / (hbar q F)
%     f = (dphi_IFL / phi)^2, v = 1 - f + (f/6) ln f, t = 1 + f/9 - (f/18) ln f
% (energies in J).  With A* = 4 pi q m kB^2 / h^3 this is Fowler-Nordheim,
% q^3 F^2 / (8 pi h phi t^2) exp(-b v).  Valid while c kT < 1, i.e. above the
% field limit of D3RP_schottky_leakage_closed_form.m (where c kT = 1); NaN
% where c kT > max_ckT (default 0.8) or where the image force removes the
% barrier (f >= 1), and everywhere when the barrier is gone (barrier_eV <= 0,
% e.g. lowered below zero by interface dipoles).  The check for D3RP_schottky_leakage.m at high field.
% conditions.schottky_tunneling_mass, schottky_ifl_eps_r and
% schottky_richardson_A_cm2K2 set the material.
% Python twin: pyKROGER_v2.0/src/pykroger/d3rp/schottky.py
% constants (optional; D3RP_barrier_carrier_constants.m): the mass, eps_r
% and Richardson constant of a barrier's carrier, in place of the electron
% values of conditions.
if nargin < 5 || isempty(max_ckT)
    max_ckT = 0.8;
end
si = D3RP_si_constants();
charge = si.elementary_charge_C;
hbar = si.reduced_planck_J_s;
electron_mass = si.electron_mass_kg;
eps0 = si.vacuum_permittivity_F_m;
boltzmann_eV = si.boltzmann_eV_K;
if nargin < 6
    constants = [];
end
[mass_ratio, eps_r, richardson] = D3RP_barrier_constant_values(conditions, constants);
mass = mass_ratio*electron_mass;
if ~(barrier_eV > 0)
    J_FE = NaN(size(field_V_cm));
    return
end
field = abs(field_V_cm)*100;
phi = barrier_eV*charge;
kT = boltzmann_eV*T*charge;
image_lowering_eV = sqrt(charge*field/(4*pi*eps_r*eps0));
f = (image_lowering_eV/barrier_eV).^2;
f_safe = min(max(f, 1e-300), 1);
v = 1 - f_safe + f_safe/6.*log(f_safe);
t = 1 + f_safe/9 - f_safe/18.*log(f_safe);
b = 4*sqrt(2*mass)*phi^1.5./(3*hbar*charge*field);
c = 2*sqrt(2*mass*phi)*t./(hbar*charge*field);
ckT = c*kT;
thermal = pi*ckT./sin(pi*ckT);
boltzmann_J = boltzmann_eV*charge;
J_FE = richardson/boltzmann_J^2*exp(-b.*v)./c.^2.*thermal;
isValid = (ckT <= max_ckT) & (f < 1);
J_FE(~isValid) = NaN;
end
