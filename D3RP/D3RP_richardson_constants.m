function constants = D3RP_richardson_constants(conditions, carriers)
% Richardson constant A* (A/cm2/K2) of every carrier of carriers (a
% carrier_list.m struct), K x 1: D3RP_barrier_richardson_constant.m of the
% band carriers (the given schottky_richardson_A_cm2K2 or
% schottky_richardson_hole_A_cm2K2 when present, else A0*carrier_mstar_th
% with A0 = 4*pi*q*m0*kB^2/h^3 = 120.17 A/cm2/K2,
% D3RP_free_electron_richardson.m; shared with the tunneling through the
% barriers); NaN for localized carriers.
% pyKROGER: pykroger.d3rp.thermionic_contact.richardson_constants
masses = D3RP_thermal_masses(conditions, carriers.K);
constants = NaN(carriers.K, 1);
isBand = logical(carriers.is_band(:));
isElectron = logical(carriers.is_electron(:));
for k = 1:carriers.K
    if ~isBand(k)
        continue
    end
    if isElectron(k)
        constants(k) = D3RP_barrier_richardson_constant(conditions, 'electron', masses(k));
    else
        constants(k) = D3RP_barrier_richardson_constant(conditions, 'hole', masses(k));
    end
end
end
