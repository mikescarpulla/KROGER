function mesh = D3RP_mesh(conditions, symmetric)
% 1D vertex-centered finite-volume mesh across the wafer thickness.
% Geometric refinement at the surface(s): first spacing mesh_h0_nm, growth
% ratio mesh_ratio, capped at mesh_hmax_um.  If symmetric, only the half
% wafer 0..L/2 is meshed and x = L/2 is a mirror (zero flux, zero field).
% Layered wafer (conditions.layers, D3RP_layers.m): the thickness is the sum
% of the layer thicknesses, every layer interface gets a node and the same
% refinement as a surface, and mesh.layer_weights (n x J) and
% mesh.fixed_charge (1 x J, N_D - N_A, cm^-3) hold the layer content of each
% control volume (D3RP_layer_nodes.m); a layered wafer is never symmetric.
h0 = conditions.mesh_h0_nm*1e-7;
r = conditions.mesh_ratio;
hmax = conditions.mesh_hmax_um*1e-4;
layers = D3RP_layers(conditions);
hasLayers = ~isempty(layers);
if hasLayers
    if symmetric
        error('D3RP_mesh: a layered wafer (conditions.layers) needs both faces (symmetry_flag Off)')
    end
    x = 0;
    for k = 1:layers.count
        segment = local_graded(layers.thickness_cm(k), h0, r, hmax, false);
        segment = layers.interfaces_cm(k) + segment(2:end);
        segment(end) = layers.interfaces_cm(k + 1);
        x = [x, segment];
    end
else
    L = conditions.thickness_um*1e-4;
    x = local_graded(L, h0, r, hmax, symmetric);
end
mesh.x = x;
mesh.J = numel(x);
mesh.h = diff(x);
V = zeros(1, mesh.J);
V(1:end-1) = V(1:end-1) + mesh.h/2;
V(2:end) = V(2:end) + mesh.h/2;
mesh.V = V;
mesh.symmetric = symmetric;
mesh.L0 = x(end);    % position of the last node at t = 0 (back surface, or mirror plane)
if hasLayers
    nodes = D3RP_layer_nodes(layers, x);
    mesh.layer_weights = nodes.weights;
    mesh.fixed_charge = nodes.fixed_charge;
end
end


function x = local_graded(L, h0, r, hmax, symmetric)
% nodes 0..L refined at both ends (0..L/2 only if symmetric)
Lh = L/2;
x = 0;
h = h0;
while x(end) + h < Lh
    x(end+1) = x(end) + h;
    h = min(h*r, hmax);
end
gapLast = Lh - x(end);
isTiny = gapLast < 0.3*h;
if isTiny
    x(end) = Lh;
else
    x(end+1) = Lh;
end
if ~symmetric
    x = [x, L - fliplr(x(1:end-1))];
end
end
