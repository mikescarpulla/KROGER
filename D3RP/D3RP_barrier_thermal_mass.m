function mass = D3RP_barrier_thermal_mass(conditions, carrier)
% conditions.carrier_mstar_th of the first band carrier of this kind
% (carrier_list.m order); NaN when not given.
% pyKROGER: pykroger.d3rp.barrier._thermal_mass
mass = NaN;
if ~isfield(conditions, 'carrier_mstar_th')
    return
end
carriers = carrier_list(0, 0, 1, 1, conditions);
masses = double(conditions.carrier_mstar_th(:));
for k = 1:carriers.K
    if carriers.is_band(k) && (logical(carriers.is_electron(k)) == strcmp(carrier, 'electron'))
        if k <= numel(masses)
            mass = masses(k);
        end
        return
    end
end
end
