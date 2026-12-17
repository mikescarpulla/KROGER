function eps_r = D3RP_face_permittivity(model, conditions, num_faces)
% eps_r of every face (1 x num_faces): conditions.eps_r, or the layers'
% values with a band profile (D3RP_band_profile.m).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (face_permittivity).
eps_r = conditions.eps_r*ones(1, num_faces);
if isfield(model, 'band_profile') && ~isempty(model.band_profile)
    eps_r = model.band_profile.eps_r_face;
end
end
