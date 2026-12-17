function out = D3RP_shifted_model(model, conditions, dEc, dEv, lnNc_ratio, lnNv_ratio)
% The model with uniform band offsets: bands, carrier levels, g and lnN
% shifted (for the bulk state of a layer, D3RP_layer_band_model.m, and the
% boundary values of a contact, D3RP_contact_model.m).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (shifted_model).
[shift_g, shift_lnN] = D3RP_species_shifts(model, conditions, dEc, dEv, lnNc_ratio, lnNv_ratio);
out = model;
out.g = model.g + shift_g(:, 1);
out.lnN = model.lnN + shift_lnN(:, 1);
bands = model.bands;
bands.Ec = model.bands.Ec + dEc;
bands.Ev = model.bands.Ev + dEv;
bands.Eg = bands.Ec - bands.Ev;
bands.Nc = model.bands.Nc*exp(lnNc_ratio);
bands.Nv = model.bands.Nv*exp(lnNv_ratio);
kT = conditions.kB*conditions.T_anneal;
bands.ni = sqrt(bands.Nc*bands.Nv)*exp(-bands.Eg/(2*kT));
out.bands = bands;
carriers = carrier_list(bands.Ec, bands.Ev, bands.Nc, bands.Nv, conditions);
out.car_E = carriers.E;
out.band_profile = [];
end
