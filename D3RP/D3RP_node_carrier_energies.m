function levels = D3RP_node_carrier_energies(model)
% Levels E_k of the electronic carriers at every node (K x J), or the column
% model.car_E without a band profile (D3RP_band_profile.m).  g = -q*E, so
% dE = car_sgn*dg.
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (node_carrier_energies).
levels = model.car_E(:);
if isfield(model, 'band_profile') && ~isempty(model.band_profile)
    levels = levels + model.car_sgn(:).*model.band_profile.shift_g(model.icar, :);
end
end
