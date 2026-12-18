function [n, dn] = D3RP_interface_states_equilibrium(interface, phi, E_ref, kT)
% Sheet density of every interface state (cm^-2) in equilibrium with the
% electron electrochemical potential E_ref at its node (phi: the nodes'
% psi/kBT), and d(density)/d(phi of its node) (D3RP_interface_states_build.m).
% Python: pykroger.d3rp.interface_states (equilibrium_densities).
n = zeros(interface.n_unknowns, 1);
dn = zeros(interface.n_unknowns, 1);
for k = 1:numel(interface.entries)
    info = interface.entries(k);
    if strcmp(info.kind, 'interface')
        continue
    end
    Ec = interface.node_Ec(info.node);
    S = numel(info.charges);
    for b = 1:size(info.depths_eV, 1)
        index = info.unknowns((b-1)*S + (1:S));
        % ln(B/A) of each transition: (E_F - E_t)/kBT, E_t = Ec - d - kT phi, E_F = E_ref
        step = (E_ref + kT*phi(info.node) - (Ec - info.depths_eV(b, :)))/kT;
        logWeight = [0, cumsum(step)];
        weight = exp(logWeight - max(logWeight));
        share = weight/sum(weight);
        % electrons added relative to the first state
        electrons = 0:S-1;
        n(index) = info.bin_density_cm2(b)*share;
        dn(index) = n(index)'.*(electrons - sum(share.*electrons));
    end
end
% sheet species of conditions.interfaces: their initial densities
if isfield(interface, 'faces') && ~isempty(interface.faces)
    faces = interface.faces;
    n(faces.first_unknown + (1:faces.n_sheet)) = faces.s_initial;
end
end
