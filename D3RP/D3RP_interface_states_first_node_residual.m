function residual = D3RP_interface_states_first_node_residual(interface, model, conditions, mesh, phi, c, n)
% Poisson residual of the first node without the interfacial layer term,
% with the sheet charge of the interface states (C/cm^2).
% Python: pykroger.d3rp.interface_states (first_node_residual).
kT = conditions.kB*conditions.T_anneal;
epsV = conditions.eps_r*conditions.eps0*kT;
e = conditions.q;
rho1 = model.q(:)'*c(:, 1);
if isfield(mesh, 'fixed_charge')
    rho1 = rho1 + mesh.fixed_charge(1);
end
sheet = D3RP_interface_states_charge(interface, n, mesh.J);
residual = -epsV*(phi(2) - phi(1))/mesh.h(1) - e*mesh.V(1)*rho1 - e*sheet(1);
end
