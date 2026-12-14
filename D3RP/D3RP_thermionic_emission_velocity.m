function velocity = D3RP_thermionic_emission_velocity(conditions, carrier_index)
% Thermionic-emission (Richardson) velocity sqrt(kBT/(2*pi*m*)) (cm/s) of the
% carrier carrier_index (conditions.carrier_mstar_th), for
% conditions.carrier_surface_velocity_<side>_cm_s of a Schottky contact
% (= A* T^2/(q*N) with the Richardson constant A*).  With
% conditions.schottky_thermionic_emission_contact the solver derives the
% band-carrier velocities of a Schottky contact itself
% (D3RP_thermionic_contact_setup.m).
electronMassKg = 9.1093837015e-31;
mass = conditions.carrier_mstar_th(carrier_index)*electronMassKg;
energy = conditions.kB*conditions.T_anneal*conditions.q;
velocity = 100*sqrt(energy/(2*pi*mass));
end
