function shifts = D3RP_trap_node_shifts(setup, model, band_shift, nodes)
% The nodeShifts of D3RP_trap_tunneling_terms.m at the device nodes (frame
% order) of setup, or [] without a band profile (band_shift empty, the
% shifts s of D3RP_node_shift.m):
%   ln_K   reactions x m, ln K + sum_i S_ir s_i at the nodes
%   ln_N   1 x m, ln N of the carrier plus its dlnN at the nodes
%   image  1 x m, eV, the carrier's image energy (D3RP_image_potential_shift.m)
% Python twin: pyKROGER/src/pykroger/d3rp/trap_tunneling.py (trap_node_shifts).
shifts = [];
if isempty(band_shift) || ~isfield(model, 'band_profile') || isempty(model.band_profile)
    return
end
profile = model.band_profile;
carrier = setup.barrier.species;
reaction_shift = model.rx.S'*band_shift;
shifts.ln_K = setup.ln_K(:) + reaction_shift(setup.reactions, nodes);
shifts.ln_N = setup.ln_N + reshape(profile.shift_lnN(carrier, nodes), 1, []);
if isfield(profile, 'image_g') && ~isempty(profile.image_g)
    shifts.image = reshape(profile.image_g(carrier, nodes), 1, []);
else
    shifts.image = zeros(1, numel(nodes));
end
end
