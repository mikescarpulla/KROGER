function shift = D3RP_node_shift(model, kT)
% s = dg/kBT - dlnN (Ns x J) of the band profile (D3RP_band_profile.m), or [].
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (node_shift).
shift = [];
if isfield(model, 'band_profile') && ~isempty(model.band_profile)
    shift = model.band_profile.shift_g/kT - model.band_profile.shift_lnN;
end
end
