function image = D3RP_image_level_shift(model)
% The image part of the carrier levels (K x J, eV; D3RP_image_potential_shift.m),
% or [] without it: car_sgn times image_g of the carrier species.
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (image_level_shift).
image = [];
if ~isfield(model, 'band_profile') || isempty(model.band_profile)
    return
end
if ~isfield(model.band_profile, 'image_g') || isempty(model.band_profile.image_g)
    return
end
image = model.car_sgn(:).*model.band_profile.image_g(model.icar, :);
end
