function constants = D3RP_barrier_carrier_constants(conditions, carrier)
% mass (m0), eps_r and Richardson constant (A/cm2/K2) of one barrier carrier
% ('electron' or 'hole'); NaN where conditions does not give them.
% pyKROGER: pykroger.d3rp.barrier.carrier_constants
massField = D3RP_barrier_constant_fields(carrier);
constants = struct();
constants.mass = local_first_number(conditions, massField);
constants.eps_r = local_first_number(conditions, 'schottky_ifl_eps_r');
constants.richardson = D3RP_barrier_richardson_constant(conditions, carrier, D3RP_barrier_thermal_mass(conditions, carrier));
end


function value = local_first_number(conditions, field)
value = NaN;
if isfield(conditions, field) && ~isempty(conditions.(field))
    value = double(conditions.(field)(1));
end
end
