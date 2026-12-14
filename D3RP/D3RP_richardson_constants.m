function constants = D3RP_richardson_constants(conditions, carriers)
% Richardson constant A* (A/cm2/K2) of every carrier of carriers (a
% carrier_list.m struct), K x 1: the given schottky_richardson_A_cm2K2 for
% the band electrons when present, else A0*carrier_mstar_th with
% A0 = 4*pi*q*m0*kB^2/h^3 = 120.17 A/cm2/K2 (D3RP_free_electron_richardson.m);
% NaN for localized carriers.
% pyKROGER: pykroger.d3rp.thermionic_contact.richardson_constants
masses = D3RP_thermal_masses(conditions, carriers.K);
constants = D3RP_free_electron_richardson()*masses;
isBand = logical(carriers.is_band(:));
if isfield(conditions, 'schottky_richardson_A_cm2K2')
    given = conditions.schottky_richardson_A_cm2K2(1);
    bandElectrons = isBand & logical(carriers.is_electron(:));
    constants(bandElectrons) = given;
end
constants(~isBand) = NaN;
end
