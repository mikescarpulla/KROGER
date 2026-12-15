function [massField, richardsonField] = D3RP_barrier_constant_fields(carrier)
% The conditions fields of a barrier carrier's tunneling mass / m0 and
% Richardson constant (A/cm2/K2).
% pyKROGER: pykroger.d3rp.barrier.CONSTANT_FIELDS
if strcmp(carrier, 'electron')
    massField = 'schottky_tunneling_mass';
    richardsonField = 'schottky_richardson_A_cm2K2';
else
    massField = 'schottky_tunneling_mass_hole';
    richardsonField = 'schottky_richardson_hole_A_cm2K2';
end
end
