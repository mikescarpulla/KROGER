function interface = D3RP_interface_states_metal_potential(interface, model, conditions, mesh, phi, c, n)
% phi_metal of an interfacial layer at the left contact such that the state
% (phi, c, n) satisfies the first node's Poisson row (Gauss's law across the
% layer; D3RP_interface_states_build.m).  Unchanged without a layer.
% Python: pykroger.d3rp.interface_states (set_metal_potential).
if isempty(interface.layer)
    return
end
residual = D3RP_interface_states_first_node_residual(interface, model, conditions, mesh, phi, c, n);
interface.phi_metal = phi(1) + residual/interface.layer.K;
end
