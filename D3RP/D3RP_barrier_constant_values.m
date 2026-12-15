function [mass, eps_r, richardson] = D3RP_barrier_constant_values(conditions, constants)
% mass (m0), eps_r and Richardson constant (A/cm2/K2) of a barrier's carrier
% for the tunneling functions: from constants (D3RP_barrier_carrier_constants.m)
% when given and not empty, else the electron values of conditions.
% pyKROGER: pykroger.d3rp.schottky._constants
if nargin > 1 && ~isempty(constants)
    mass = constants.mass;
    eps_r = constants.eps_r;
    richardson = constants.richardson;
    return
end
mass = conditions.schottky_tunneling_mass;
eps_r = conditions.schottky_ifl_eps_r;
richardson = conditions.schottky_richardson_A_cm2K2;
end
