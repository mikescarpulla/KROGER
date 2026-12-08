function velocity = D3RP_surface_carrier_velocity(conditions, side, numCarriers)
% Surface recombination velocity (cm/s) of every electronic carrier at one
% side: conditions.carrier_surface_velocity_left_cm_s / _right_cm_s (one
% entry per carrier, or one for all; Inf or NaN or missing = equilibrium
% with the pinned surface Fermi level (Dirichlet), finite = Robin exchange
% v*(c - c_s), 0 = blocking).  D3RP_thermionic_emission_velocity.m gives
% the velocity of a thermionic-emission (Schottky) contact.
name = ['carrier_surface_velocity_', side, '_cm_s'];
if ~isfield(conditions, name)
    velocity = Inf(numCarriers, 1);
    return
end
velocity = conditions.(name)(:);
if numel(velocity) == 1
    velocity = velocity*ones(numCarriers, 1);
end
if numel(velocity) ~= numCarriers
    error('conditions.%s needs one entry per carrier (%d)', name, numCarriers)
end
velocity(isnan(velocity)) = Inf;
end
