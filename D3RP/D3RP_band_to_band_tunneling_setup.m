function setup = D3RP_band_to_band_tunneling_setup(model, conditions)
% The inputs of the band-to-band tunneling (off by default: [] when
% conditions.band_to_band_tunneling_prefactor is missing or 0).  The local
% model of Hurkx, Klaassen and Knuvers (IEEE Trans. Electron Devices 39, 331
% (1992), https://doi.org/10.1109/16.121690) gives the net recombination rate
% of the band electron and hole at each node,
%   U = A |F|^sigma exp(-F0/|F|) (n p - ni^2)/((n + ni)(p + ni))   (cm^-3 s^-1)
% with F the field at the node (V/cm) and the inputs
%   conditions.band_to_band_tunneling_prefactor   A (cm^-3 s^-1 (V/cm)^-sigma)
%   conditions.band_to_band_tunneling_field_V_cm  F0 (V/cm)
%   conditions.band_to_band_tunneling_power       sigma (default 2)
% ni^2 = E_b/k_f of the band_to_band reaction e + h -> 0 of the band electron
% and hole (rxns_generate with gen.B_rad > 0), which has to be in the network.
% Returns a struct: electron, hole (species indices), reaction (its index in
% model.rx), prefactor, field_V_cm, power.
% pyKROGER: pykroger.d3rp.band_to_band_tunneling.band_to_band_tunneling_setup
setup = [];
if ~isfield(conditions, 'band_to_band_tunneling_prefactor') || isempty(conditions.band_to_band_tunneling_prefactor)
    return
end
prefactor = conditions.band_to_band_tunneling_prefactor;
if prefactor == 0
    return
end
if ~(prefactor > 0)
    error('D3RP:band_to_band_tunneling', 'conditions.band_to_band_tunneling_prefactor: give a positive number (or 0 for off)');
end
if ~isfield(conditions, 'band_to_band_tunneling_field_V_cm') || isempty(conditions.band_to_band_tunneling_field_V_cm) || ~(conditions.band_to_band_tunneling_field_V_cm > 0)
    error('D3RP:band_to_band_tunneling', 'conditions.band_to_band_tunneling_field_V_cm: give the positive field F0 (V/cm)');
end
power = 2;
if isfield(conditions, 'band_to_band_tunneling_power') && ~isempty(conditions.band_to_band_tunneling_power)
    power = conditions.band_to_band_tunneling_power;
end
if ~isfield(model, 'ie') || ~isfield(model, 'ih')
    error('D3RP:band_to_band_tunneling', 'band-to-band tunneling needs a band electron and a band hole');
end
ie = model.ie;
ih = model.ih;
Mf = full(model.rx.Mf);
Mb = full(model.rx.Mb);
reaction = 0;
for r = 1:size(Mf, 1)
    reactants = find(Mf(r, :));
    if isequal(sort(reactants), sort([ie, ih])) && all(Mf(r, reactants) == 1) && ~any(Mb(r, :))
        reaction = r;
        break
    end
end
if reaction == 0
    error('D3RP:band_to_band_tunneling', 'band-to-band tunneling needs the band_to_band reaction e + h -> 0 of the band electron and hole in the network (gen.B_rad > 0 in rxns_generate)');
end
setup.electron = ie;
setup.hole = ih;
setup.reaction = reaction;
setup.prefactor = prefactor;
setup.field_V_cm = conditions.band_to_band_tunneling_field_V_cm;
setup.power = power;
end
