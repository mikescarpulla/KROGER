function [Ec, Ev] = D3RP_node_bands(model)
% Ec and Ev at every node (1 x J), or the material values without a band
% profile (D3RP_band_profile.m).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (node_bands).
Ec = model.bands.Ec;
Ev = model.bands.Ev;
if isfield(model, 'band_profile') && ~isempty(model.band_profile)
    Ec = Ec + model.band_profile.dEc;
    Ev = Ev + model.band_profile.dEv;
end
end
