function bc = D3RP_image_potential_contact_bc(bc, model, conditions, side)
% The surface conditions of one contact (D3RP_surface_bc.m) with the image
% potential (D3RP_image_potential_shift.m): every species that exchanges
% with the metal gets c_s*exp(-image_g/kT) and v*exp(+image_g/kT) at the
% contact node, so v*c_s is unchanged and the flux is zero at equilibrium.
% The thermionic contact keeps its factor exp(dphi/kT)
% (D3RP_image_force_factor.m), the height of the image-lowered barrier top
% above the bottom of the well at the contact node less E(d_c), so the
% emission over the lowered top is counted once (Crowell and Sze,
% Solid-State Electron. 9, 1035 (1966),
% https://doi.org/10.1016/0038-1101(66)90127-4).  bc is unchanged at a
% contact without images.
% Python twin: pyKROGER/src/pykroger/d3rp/image_potential.py (image_contact_bc).
if ~D3RP_image_potential_on(conditions)
    return
end
if ~isfield(model, 'band_profile') || isempty(model.band_profile) || ~isfield(model.band_profile, 'image_g') || isempty(model.band_profile.image_g)
    return
end
profile = model.band_profile;
if ~any(strcmp(side, D3RP_image_potential_sides(conditions, profile.symmetric)))
    return
end
kT = conditions.kB*conditions.T_anneal;
node = 1;
if strcmp(side, 'right')
    node = size(profile.image_g, 2);
end
lnFactor = -profile.image_g(:, node)/kT;
exchanging = reshape(bc.type, [], 1) > 0;
robin = reshape(bc.type, [], 1) == 2;
c = reshape(bc.c, [], 1);
v = reshape(bc.v, [], 1);
c(exchanging) = c(exchanging).*exp(min(lnFactor(exchanging), 690));
v(robin) = v(robin).*exp(-lnFactor(robin));
bc.c = reshape(c, size(bc.c));
bc.v = reshape(v, size(bc.v));
end
