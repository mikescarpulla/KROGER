function [dEc, dEv, lnNc_ratio, lnNv_ratio, eps_r] = D3RP_layer_band_values(inputs, k, fraction)
% Band offsets of layer k against the material at the fraction 0 (front)
% .. 1 (back) of its thickness (D3RP_layer_band_inputs.m):
%   dEc = -(chi - chi_material),  dEv = dEc - (Eg - Eg_material(TRef)),
%   lnNc_ratio = ln(Nc/Nc_material(TRef)), lnNv_ratio likewise, and eps_r.
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (_layer_values, _offsets).
fraction = min(max(fraction, 0), 1);
affinity = inputs.electron_affinity_eV(k, 1) + fraction*(inputs.electron_affinity_eV(k, 2) - inputs.electron_affinity_eV(k, 1));
band_gap = inputs.band_gap_eV(k, 1) + fraction*(inputs.band_gap_eV(k, 2) - inputs.band_gap_eV(k, 1));
lnNc = log(inputs.Nc_cm3(k, 1)) + fraction*(log(inputs.Nc_cm3(k, 2)) - log(inputs.Nc_cm3(k, 1)));
lnNv = log(inputs.Nv_cm3(k, 1)) + fraction*(log(inputs.Nv_cm3(k, 2)) - log(inputs.Nv_cm3(k, 1)));
eps_r = inputs.eps_r(k, 1) + fraction*(inputs.eps_r(k, 2) - inputs.eps_r(k, 1));
material = inputs.material;
dEc = -(affinity - material.electron_affinity_eV);
dEv = dEc - (band_gap - material.band_gap_eV);
lnNc_ratio = exp(lnNc)/material.Nc_cm3;
lnNc_ratio = log(lnNc_ratio);
lnNv_ratio = exp(lnNv)/material.Nv_cm3;
lnNv_ratio = log(lnNv_ratio);
end
