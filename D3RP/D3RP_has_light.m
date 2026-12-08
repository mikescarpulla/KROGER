function hasLight = D3RP_has_light(conditions)
% True when the conditions define optical generation (D3RP_light_settings.m).
hasLight = isfield(conditions, 'light_photon_flux_cm2_s') || isfield(conditions, 'generation_function');
end
