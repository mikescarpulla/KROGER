function derived = D3RP_thermionic_contact_carriers(conditions, side)
% Logical K x 1 mask over the carriers (carrier_list.m order): the band
% carriers whose contact velocity at side is derived from thermionic emission
% (D3RP_thermionic_contact_on.m at side and a Schottky contact there).
% pyKROGER: pykroger.d3rp.thermionic_contact.thermionic_contact_carriers
carriers = carrier_list(0, 0, 1, 1, conditions);
derived = false(carriers.K, 1);
isDerived = D3RP_thermionic_contact_on(conditions, side) && D3RP_is_schottky_contact(conditions, side);
if isDerived
    derived = logical(carriers.is_band(:));
end
end
