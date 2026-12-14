function masses = D3RP_thermal_masses(conditions, numCarriers)
% Thermal masses conditions.carrier_mstar_th (/m0), numCarriers x 1, NaN
% where not given.
% pyKROGER: pykroger.d3rp.thermionic_contact._thermal_masses
masses = NaN(numCarriers, 1);
if ~isfield(conditions, 'carrier_mstar_th')
    return
end
given = double(conditions.carrier_mstar_th(:));
count = min(numel(given), numCarriers);
masses(1:count) = given(1:count);
end
