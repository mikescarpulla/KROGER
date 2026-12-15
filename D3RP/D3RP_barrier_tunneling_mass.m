function mass = D3RP_barrier_tunneling_mass(conditions, carrier, field)
% Tunneling mass / m0 of the band electrons or holes: conditions.(field) when
% given (e.g. trap_field_enhancement_mass_electron), else the barrier's
% schottky_tunneling_mass or schottky_tunneling_mass_hole (NaN when none).
% pyKROGER: pykroger.d3rp.barrier.tunneling_mass
if nargin > 2 && ~isempty(field) && isfield(conditions, field)
    mass = local_first_number(conditions.(field));
    return
end
massField = D3RP_barrier_constant_fields(carrier);
mass = NaN;
if isfield(conditions, massField)
    mass = local_first_number(conditions.(massField));
end
end


function value = local_first_number(given)
value = NaN;
if ~isempty(given)
    value = double(given(1));
end
end
