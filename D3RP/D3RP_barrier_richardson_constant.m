function constant = D3RP_barrier_richardson_constant(conditions, carrier, thermalMass)
% Richardson constant A* (A/cm2/K2) of the band electrons or holes: the given
% schottky_richardson_A_cm2K2 (electrons) or schottky_richardson_hole_A_cm2K2
% (holes) when present, else A0 times the thermal mass / m0 (NaN when that is
% not given).  Used by the thermionic contact and by every barrier.
% pyKROGER: pykroger.d3rp.barrier.richardson_constant
[~, field] = D3RP_barrier_constant_fields(carrier);
if isfield(conditions, field)
    constant = local_first_number(conditions.(field));
    return
end
constant = D3RP_free_electron_richardson()*thermalMass;
end


function value = local_first_number(given)
value = NaN;
if ~isempty(given)
    value = double(given(1));
end
end
