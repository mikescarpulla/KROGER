function velocity = D3RP_thermionic_contact_velocity(conditions, carriers)
% Richardson velocity A* T^2/(q N) (cm/s) of every carrier of carriers (a
% carrier_list.m struct at T_anneal, carriers.N its effective densities of
% states), K x 1; NaN for localized carriers.  A* from
% D3RP_richardson_constants.m.  With the solver's N, v*c_s equals the
% thermionic current A* T^2 exp(-phi_B/kT) of the over-the-barrier term of
% the WKB leakage (D3RP_schottky_leakage.m).
% pyKROGER: pykroger.d3rp.thermionic_contact.thermionic_contact_velocity
si = D3RP_si_constants();
elementaryChargeC = si.elementary_charge_C;
temperature = conditions.T_anneal;
velocity = D3RP_richardson_constants(conditions, carriers)*temperature^2./(elementaryChargeC*carriers.N(:));
end
