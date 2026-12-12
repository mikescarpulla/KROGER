function mesh = D3RP_mesh_from_nodes(x, conditions)
% Full-wafer mesh on given node positions x (cm, increasing), e.g. the last
% profile of a previous run (KROGER.D3RP1D_TD start).  Same fields as
% D3RP_mesh.m; with conditions of a layered wafer (conditions.layers) also
% the layer content of the control volumes (mesh.layer_weights,
% mesh.fixed_charge).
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
if nargin > 1
    layers = D3RP_layers(conditions);
    if ~isempty(layers)
        nodes = D3RP_layer_nodes(layers, x);
        mesh.layer_weights = nodes.weights;
        mesh.fixed_charge = nodes.fixed_charge;
    end
end
end
