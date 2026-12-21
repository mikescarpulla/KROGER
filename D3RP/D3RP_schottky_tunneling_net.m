function tunneling = D3RP_schottky_tunneling_net(x_um, barrier_eV, EFn_eV, T, conditions, options)
% Net tunneling current through a Schottky barrier, energy by energy, as a
% function of the solution (the source term of schottky_tunneling_feedback).
% For every electron energy E below the top of the image-force lowered
% barrier U(x) = E_c(x) - E_F(metal) - q/(16 pi eps x) the net current carried
% at E is (Li, Jena, Xing, J. Appl. Phys. 131, 015702 (2022),
% https://doi.org/10.1063/5.0070668, with the backflow of the electrons in
% the semiconductor kept)
%   dJ(E) = (A* T/kB) P(E) ln[(1 + exp((E_Fm - E)/kT))/(1 + exp((E_Fn(x_t) - E)/kT))] dE
% P(E) = exp(-2 int sqrt(2 m (U - E))/hbar dx) over the classically
% forbidden parts of the barrier, x_t(E) the exit (turning) point on the
% semiconductor side, E_Fm the metal Fermi level and E_Fn the electron
% quasi-Fermi level.  Positive for electrons from the metal into the
% semiconductor; zero at equilibrium (E_Fn = E_Fm everywhere) by
% construction.  It covers thermionic-field and field emission; the current
% over the barrier top stays with the thermionic contact
% (D3RP_thermionic_contact_setup.m).
%   x_um        node depths (um, x = 0 at the metal)
%   barrier_eV  E_c - E_F(metal) at the nodes (eV)
%   EFn_eV      E_Fn - E_F(metal) at the nodes (eV)
%   T           temperature (K)
%   conditions  schottky_tunneling_mass, schottky_ifl_eps_r,
%               schottky_richardson_A_cm2K2
%   options     (optional struct) depth_nm (200), num_energies (200),
%               sub_points (8 midpoints per cell for the tunneling exponent),
%               energy_floor_eV ([]: where the metal-to-semiconductor
%               integrand falls below floor_tolerance (1e-9) of its peak,
%               searched down to deepest_eV (-20) and never below the lowest
%               barrier value in the depth)
% The barrier and E_Fn are linear in each cell, so the current is a smooth
% function of the nodal values.  Returns a struct: energies_eV,
% bin_width_eV (trapezoid weights), transmission, supply, current_A_cm2 (net
% current of each bin), J_net_A_cm2 (their sum), exit_x_um (NaN where no
% exit), exit_cell (index j of the cell [x_j, x_j+1] holding x_t, 0 where
% none), EFn_exit_eV and top_eV.
% pyKROGER: pykroger.d3rp.schottky_tunneling.tunneling_per_energy
% options.constants (optional; D3RP_barrier_carrier_constants.m): the mass, eps_r
% and Richardson constant of a barrier's carrier, in place of the electron
% values of conditions.
% conditions.schottky_tunneling_exit_spread (tau > 0; off when absent, empty
% or 0): the smooth exit of D3RP_schottky_tunneling_exit_shares.m; supply is
% then the sum over the bin's shares of share x supply at the share's exit,
% and exit_x_um, exit_cell and EFn_exit_eV stay those of the deepest exit.
if nargin < 6
    options = struct();
end
depth_nm = local_option(options, 'depth_nm', 200);
num_energies = local_option(options, 'num_energies', 200);
sub_points = local_option(options, 'sub_points', 8);
energy_floor_eV = local_option(options, 'energy_floor_eV', []);
floor_tolerance = local_option(options, 'floor_tolerance', 1e-9);
deepest_eV = local_option(options, 'deepest_eV', -20);
si = D3RP_si_constants();
charge = si.elementary_charge_C;
hbar = si.reduced_planck_J_s;
electron_mass = si.electron_mass_kg;
eps0 = si.vacuum_permittivity_F_m;
boltzmann_eV = si.boltzmann_eV_K;
[mass, eps_r, richardson] = D3RP_barrier_constant_values(conditions, local_option(options, 'constants', []));
kT = boltzmann_eV*T;
x_nm = x_um(:)*1e3;
barrier = barrier_eV(:);
EFn = EFn_eV(:);
num_nodes = numel(x_nm);

% midpoints of sub_points equal parts of every cell within depth_nm
num_cells = sum(x_nm < depth_nm);
num_cells = min(max(num_cells, 1), num_nodes - 1);
fractions = ((1:sub_points)' - 0.5)/sub_points;
cell_widths = diff(x_nm(1:num_cells + 1));
cells = kron((1:num_cells)', ones(sub_points, 1));
right_weight = repmat(fractions, num_cells, 1);
lengths = cell_widths(cells)/sub_points;
positions = x_nm(cells) + right_weight.*cell_widths(cells);
u = (1 - right_weight).*barrier(cells) + right_weight.*barrier(cells + 1);
image = charge./(16*pi*eps_r*eps0*positions*1e-9);
u_effective = u - image;
top = max(u_effective);
lowest = min(u_effective);
kappa_scale = sqrt(2*mass*electron_mass*charge)/hbar*1e-9;
prefactor = richardson*T^2/kT;

if isempty(energy_floor_eV)
    coarse = linspace(max(deepest_eV, lowest), top, 200);
    [transmission, supply] = local_one_way(coarse, u_effective, lengths, kappa_scale, kT);
    values = transmission.*supply;
    keep = find(values >= floor_tolerance*max(values));
    floor_energy = coarse(1);
    if ~isempty(keep)
        floor_energy = coarse(max(keep(1) - 1, 1));
    end
else
    floor_energy = energy_floor_eV;
end
floor_energy = min(max(floor_energy, lowest), top);
energies = linspace(floor_energy, top, num_energies);
bin_width = (top - floor_energy)/(num_energies - 1)*ones(1, num_energies);
bin_width([1, end]) = 0.5*bin_width([1, end]);
transmission = local_one_way(energies, u_effective, lengths, kappa_scale, kT);

% exit point: the deepest crossing of U_eff from above E to below E
exit_x = NaN(1, num_energies);
exit_cell = zeros(1, num_energies);
EFn_exit = NaN(1, num_energies);
num_sub = numel(u_effective);
for k = 1:num_energies
    energy = energies(k);
    i = find(u_effective > energy, 1, 'last');
    if isempty(i) || i == num_sub
        continue
    end
    fraction = (u_effective(i) - energy)/(u_effective(i) - u_effective(i + 1));
    x_exit = positions(i) + fraction*(positions(i + 1) - positions(i));
    cell = find(x_nm <= x_exit, 1, 'last');
    cell = min(max(cell, 1), num_nodes - 1);
    weight = (x_exit - x_nm(cell))/(x_nm(cell + 1) - x_nm(cell));
    exit_x(k) = x_exit*1e-3;
    exit_cell(k) = cell;
    EFn_exit(k) = (1 - weight)*EFn(cell) + weight*EFn(cell + 1);
end

supply = zeros(1, num_energies);
has_exit = exit_cell > 0;
supply(has_exit) = local_log_one_plus_exp(-energies(has_exit)/kT) - local_log_one_plus_exp((EFn_exit(has_exit) - energies(has_exit))/kT);
tau = D3RP_schottky_tunneling_exit_spread(conditions);
if tau > 0
    shares = D3RP_schottky_tunneling_exit_shares(x_nm, EFn, positions, lengths, u_effective, energies, kappa_scale, kT, tau, num_cells);
    supply = shares.supply_of_bins;
end
current = prefactor*transmission.*supply.*bin_width;
tunneling = struct();
tunneling.energies_eV = energies;
tunneling.bin_width_eV = bin_width;
tunneling.transmission = transmission;
tunneling.supply = supply;
tunneling.current_A_cm2 = current;
tunneling.J_net_A_cm2 = sum(current);
tunneling.exit_x_um = exit_x;
tunneling.exit_cell = exit_cell;
tunneling.EFn_exit_eV = EFn_exit;
tunneling.top_eV = top;
end


function [transmission, supply] = local_one_way(energies, u_effective, lengths, kappa_scale, kT)
excess = max(u_effective - energies, 0);
exponent = 2*kappa_scale*sum(sqrt(excess).*lengths, 1);
transmission = exp(-exponent);
supply = local_log_one_plus_exp(-energies/kT);
end


function y = local_log_one_plus_exp(z)
y = max(z, 0) + log1p(exp(-abs(z)));
end


function value = local_option(options, name, default)
value = default;
if isfield(options, name)
    value = options.(name);
end
end
