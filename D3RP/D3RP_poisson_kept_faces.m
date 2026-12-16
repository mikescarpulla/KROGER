function psi = D3RP_poisson_kept_faces(x_cm, C, psi_old, charges, conditions, sheet)
% psi (V, 1 x J) meeting Gauss's law at every interior node for the fixed
% concentrations C (J x Ns, species charges `charges`), the layers' fixed
% charge and the interface sheet charge `sheet` (e cm^-2 per node, 1 x J),
% with psi at both faces kept at psi_old: the discretization of
% D3RP_assemble.m and of the solution checker.  pyKROGER
% d3rp.start_changes.solve_poisson_kept_faces.
kT = conditions.kB*conditions.T_anneal;
epsilonkT = conditions.eps_r*conditions.eps0*kT;
e = conditions.q;
x = reshape(x_cm, 1, []);
J = numel(x);
h = diff(x);
volume = zeros(1, J);
volume(1:J-1) = volume(1:J-1) + h/2;
volume(2:J) = volume(2:J) + h/2;
rho = reshape(C*reshape(charges, [], 1), 1, []);
layers = D3RP_layers(conditions);
if ~isempty(layers)
    nodes = D3RP_layer_nodes(layers, x);
    rho = rho + reshape(nodes.fixed_charge, 1, []);
end
source = e*volume.*rho;
if nargin > 5 && ~isempty(sheet)
    source = source + e*reshape(sheet, 1, []);
end
phiOld = reshape(psi_old, 1, [])/kT;
% rows: epsilonkT*[(phi_j - phi_{j-1})/h_{j-1} - (phi_{j+1} - phi_j)/h_j] = source_j
j = 2:J-1;
rows = [1, J, j, j, j];
columns = [1, J, j, j - 1, j + 1];
entries = [1, 1, epsilonkT*(1./h(j - 1) + 1./h(j)), -epsilonkT./h(j - 1), -epsilonkT./h(j)];
A = sparse(rows, columns, entries, J, J);
rhs = zeros(J, 1);
rhs(1) = phiOld(1);
rhs(J) = phiOld(J);
rhs(j) = source(j);
psi = reshape(A\rhs, 1, [])*kT;
end
