function lnN = D3RP_node_lnN(model, rows)
% ln N of the species rows at every node (numel(rows) x J), or the column
% model.lnN(rows) without a band profile (D3RP_band_profile.m).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (node_lnN).
lnN = model.lnN(rows);
lnN = lnN(:);
if isfield(model, 'band_profile') && ~isempty(model.band_profile)
    lnN = lnN + model.band_profile.shift_lnN(rows, :);
end
end
