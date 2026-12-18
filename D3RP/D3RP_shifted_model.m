function out = D3RP_shifted_model(model, conditions, dEc, dEv, lnNc_ratio, lnNv_ratio, database_g, database_lnN)
% The model with uniform band offsets: bands, carrier levels, g and lnN
% shifted (for the bulk state of a layer, D3RP_layer_band_model.m, and the
% boundary values of a contact, D3RP_contact_model.m); database_g and
% database_lnN (Ns x 1, optional) add the differences of a layer database
% (D3RP_layer_database_resolve.m).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (shifted_model).
[shift_g, shift_lnN] = D3RP_species_shifts(model, conditions, dEc, dEv, lnNc_ratio, lnNv_ratio);
out = model;
out.g = model.g + shift_g(:, 1);
out.lnN = model.lnN + shift_lnN(:, 1);
if nargin > 6 && ~isempty(database_g)
    out.g = out.g + database_g;
    out.lnN = out.lnN + database_lnN;
end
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
