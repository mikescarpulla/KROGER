function out = D3RP_layer_band_model(model, conditions, k)
% The model with the bands of layer k at its middle (for the bulk state of
% the layer, D3RP_initial_bulk.m); the model itself when the layers give no
% bands (D3RP_layer_band_inputs.m).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (layer_band_model).
out = model;
inputs = D3RP_layer_band_inputs(conditions);
if isempty(inputs)
    return
end
[dEc, dEv, lnNc_ratio, lnNv_ratio] = D3RP_layer_band_values(inputs, k, 0.5);
out = D3RP_shifted_model(model, conditions, dEc, dEv, lnNc_ratio, lnNv_ratio);
end
