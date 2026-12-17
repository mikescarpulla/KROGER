function [shift_g, shift_lnN] = D3RP_species_shifts(model, conditions, dEc, dEv, lnNc_ratio, lnNv_ratio)
% Shifts of every species for band offsets (1 x J each): dg (eV) and dlnN,
% both Ns x J.  A carrier on the conduction band (band electrons and
% localized carriers referenced to it, conditions.carrier_band_ref) moves
% with Ec, one on the valence band with Ev, and the band carriers take the
% local density of states; a defect chargestate of charge q is shifted by
% -q*dEv (its levels follow the local valence band).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (species_shifts).
dEc = dEc(:)';
dEv = dEv(:)';
lnNc_ratio = lnNc_ratio(:)';
lnNv_ratio = lnNv_ratio(:)';
J = numel(dEc);
bands = model.bands;
carriers = carrier_list(bands.Ec, bands.Ev, bands.Nc, bands.Nv, conditions);
shift_g = -model.q(:)*dEv;
shift_lnN = zeros(model.Ns, J);
for k = 1:carriers.K
    row = model.icar(k);
    on_conduction_band = strcmpi(carriers.band_ref{k}, 'CB');
    if on_conduction_band
        shift_g(row, :) = -model.q(row)*dEc;
    else
        shift_g(row, :) = -model.q(row)*dEv;
    end
    if carriers.is_band(k)
        if on_conduction_band
            shift_lnN(row, :) = lnNc_ratio;
        else
            shift_lnN(row, :) = lnNv_ratio;
        end
    end
end
if isfield(model, 'precips_index')
    shift_g(model.precips_index, :) = 0;
end
end
