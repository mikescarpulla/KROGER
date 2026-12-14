function charge = D3RP_interface_states_charge(interface, n, J)
% Sheet charge of the interface states at every node (1 x J, units of e per
% cm^2; D3RP_interface_states_build.m).
% Python: pykroger.d3rp.interface_states (node_charge).
charge = accumarray(interface.u_node, interface.u_charge.*n(:), [J, 1])';
end
