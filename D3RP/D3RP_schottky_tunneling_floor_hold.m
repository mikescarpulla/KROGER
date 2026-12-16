function floorEnergy = D3RP_schottky_tunneling_floor_hold(x_nm, barrier, T, conditions, held_eV, fresh_eV, constants)
% The energy floor of a time step with conditions.solver.tunneling_floor_hold:
% the floor of the step before (held_eV) while it is still good, otherwise
% the floor found afresh from the step's start (fresh_eV,
% D3RP_schottky_tunneling_source.m with an empty floor).
% A floor taken afresh every step moves every energy bin of the source a
% little between steps, so the source, and with it the electrons and the
% potential near a contact that carries a large gross current, jumps at the
% start of every step by an amount that no smaller step removes; at a tight
% rtol the steps then stay small.  The held floor is still good while it lies
% within the barrier (between its lowest value in the depth and its top),
% the metal-to-semiconductor integrand there is at most 1e-6 of its peak (no
% real current is cut off) and the energy range from it to the top is at
% most 1.25 times the range from the fresh floor (the bins stay fine).
%   x_nm, barrier  as in D3RP_schottky_tunneling_source.m
%   held_eV        [] gives fresh_eV
%   constants      (optional) a barrier's carrier constants
% pyKROGER: pykroger.d3rp.schottky_tunneling.floor_to_hold
holdTolerance = 1e-6;
rangeRatio = 1.25;
depth_nm = 200;
sub_points = 8;
deepest_eV = -20;
if nargin < 7
    constants = [];
end
floorEnergy = fresh_eV;
if isempty(held_eV)
    return
end
si = D3RP_si_constants();
charge = si.elementary_charge_C;
[mass, eps_r] = D3RP_barrier_constant_values(conditions, constants);
kT = si.boltzmann_eV_K*T;
x_nm = x_nm(:);
barrier = barrier(:);
num_cells = sum(x_nm < depth_nm);
num_cells = min(max(num_cells, 1), numel(x_nm) - 1);
fractions = ((1:sub_points)' - 0.5)/sub_points;
cell_widths = diff(x_nm(1:num_cells + 1));
cells = kron((1:num_cells)', ones(sub_points, 1));
right_weight = repmat(fractions, num_cells, 1);
lengths = cell_widths(cells)/sub_points;
positions = x_nm(cells) + right_weight.*cell_widths(cells);
u = (1 - right_weight).*barrier(cells) + right_weight.*barrier(cells + 1);
u_effective = u - charge./(16*pi*eps_r*si.vacuum_permittivity_F_m*positions*1e-9);
top = max(u_effective);
lowest = min(u_effective);
isInside = held_eV >= lowest && held_eV <= top;
if ~isInside
    return
end
if top - held_eV > rangeRatio*(top - fresh_eV)
    return
end
kappa_scale = sqrt(2*mass*si.electron_mass_kg*charge)/si.reduced_planck_J_s*1e-9;
energies = [linspace(max(deepest_eV, lowest), top, 200), held_eV];
excess = max(u_effective - energies, 0);
z = -energies/kT;
values = exp(-2*kappa_scale*sum(sqrt(excess).*lengths, 1)).*(max(z, 0) + log1p(exp(-abs(z))));
if values(end) > holdTolerance*max(values(1:end-1))
    return
end
floorEnergy = held_eV;
end
