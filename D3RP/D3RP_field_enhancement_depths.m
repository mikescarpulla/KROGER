function depths = D3RP_field_enhancement_depths(setup, model, kT)
% The level depths of the reactions of D3RP_field_enhancement_setup.m at
% every node (reactions x J, eV) with the position-dependent levels of the
% band profile (D3RP_band_profile.m, D3RP_image_potential_shift.m), or []
% without a profile (or without field enhancement):
% depth - kT (sum_i S_ir s_i - dlnN_carrier), the depth below the local band
% of the carrier, which follows the shifts of the trap's own charge states.
% Python twin: pyKROGER/src/pykroger/d3rp/trap_tunneling.py (node_depths).
depths = [];
if isempty(setup) || ~isfield(model, 'band_profile') || isempty(model.band_profile)
    return
end
shift = D3RP_node_shift(model, kT);
reaction_shift = model.rx.S'*shift;
delta_ln_K = reaction_shift(setup.reactions, :);
depths = setup.depth_eV(:) - kT*(delta_ln_K - model.band_profile.shift_lnN(setup.carrier, :));
end
