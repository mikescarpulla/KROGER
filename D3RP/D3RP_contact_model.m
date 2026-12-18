function out = D3RP_contact_model(model, conditions, side)
% The model with the bands of the contact node ('left' = first node,
% 'right' = last node) for the boundary values of that face
% (D3RP_surface_bc.m); the model itself without a band profile.
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (contact_model).
out = model;
if ~isfield(model, 'band_profile') || isempty(model.band_profile)
    return
end
profile = model.band_profile;
j = 1;
if strcmp(side, 'right')
    j = numel(profile.dEc);
end
database_g = [];
database_lnN = [];
if isfield(profile, 'database_shift_g')
    database_g = profile.database_shift_g(:, j);
    database_lnN = profile.database_shift_lnN(:, j);
end
out = D3RP_shifted_model(model, conditions, profile.dEc(j), profile.dEv(j), profile.lnNc_ratio(j), profile.lnNv_ratio(j), database_g, database_lnN);
end
