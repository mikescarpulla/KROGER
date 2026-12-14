function [velocity, charge, coefficient] = D3RP_thermionic_contact_setup(conditions, side, carriers, model)
% Thermionic-emission contact of the band carriers at a Schottky contact
% (conditions.schottky_thermionic_emission_contact, D3RP_thermionic_contact_on.m).
% Every band carrier at a Schottky contact (EFs_ref Ec or Ev at that side)
% exchanges with the metal by thermionic emission over the barrier (Crowell
% and Sze, Solid-State Electron. 9, 1035 (1966),
% https://doi.org/10.1016/0038-1101(66)90127-4):
%   flux into the metal = v*exp(dphi/kT)*(c - c_s)
%   v    = A* T^2/(q N), D3RP_thermionic_contact_velocity.m
%   c_s  = the density at the pinned surface Fermi level (no current at
%          equilibrium, whatever the lowering)
%   dphi = sqrt(q F/(4 pi eps_r eps0)), the image-force lowering at the field
%          of the first cell (D3RP_image_force_factor.m, applied in
%          D3RP_assemble.m), eps_r = conditions.schottky_ifl_eps_r
% Localized carriers keep their carrier_surface_velocity_<side>_cm_s entry;
% ohmic contacts are unchanged.
% Returns velocity (K x 1, cm/s; NaN where not derived), charge (Ns x 1: the
% carrier charge of the species with a thermionic contact, 0 for the others)
% and the coefficient of D3RP_image_force_coefficient.m (0 when none).
% pyKROGER: pykroger.d3rp.thermionic_contact.contact_setup
derived = D3RP_thermionic_contact_carriers(conditions, side);
velocity = NaN(carriers.K, 1);
charge = zeros(model.Ns, 1);
coefficient = 0;
if ~any(derived)
    return
end
thermionicVelocity = D3RP_thermionic_contact_velocity(conditions, carriers);
velocity(derived) = thermionicVelocity(derived);
for i = 1:model.Ns
    k = model.carrier(i);
    if k > 0 && derived(k)
        charge(i) = carriers.q(k);
    end
end
coefficient = D3RP_image_force_coefficient(conditions);
end
