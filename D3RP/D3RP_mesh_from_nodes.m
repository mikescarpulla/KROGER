function mesh = D3RP_mesh_from_nodes(x)
% Full-wafer mesh on given node positions x (cm, increasing), e.g. the last
% profile of a previous run (KROGER.D3RP1D_TD start).  Same fields as
% D3RP_mesh.m.
x = reshape(x, 1, []);
mesh.x = x;
mesh.J = numel(x);
mesh.h = diff(x);
V = zeros(1, mesh.J);
V(1:end-1) = V(1:end-1) + mesh.h/2;
V(2:end) = V(2:end) + mesh.h/2;
mesh.V = V;
mesh.symmetric = false;
mesh.L0 = x(end);
end
