function nodes = D3RP_layer_nodes(layers, x)
% Layer content of the control volumes of a mesh with nodes x (cm, 1 x J):
% the control volume of node j runs from the midpoint with node j-1 to the
% midpoint with node j+1 (the faces at x(1) and x(J) are the outer faces).
%   nodes.weights       n x J: fraction of the control volume of node j in
%                       layer k (each column sums to 1)
%   nodes.fixed_charge  1 x J: net fixed doping N_D - N_A averaged over the
%                       control volume (cm^-3)
% layers: D3RP_layers.m.
x = reshape(x, 1, []);
J = numel(x);
mid = 0.5*(x(1:end-1) + x(2:end));
volume_start = [x(1), mid];
volume_end = [mid, x(end)];
volume = volume_end - volume_start;
n = layers.count;
weights = zeros(n, J);
for k = 1:n
    top = layers.interfaces_cm(k);
    bottom = layers.interfaces_cm(k + 1);
    overlap = min(volume_end, bottom) - max(volume_start, top);
    weights(k, :) = max(overlap, 0)./volume;
end
% nodes outside the layers (roundoff at the faces) take the nearest layer
missing = sum(weights, 1) < 0.5;
if any(missing)
    weights(1, missing & (x <= layers.interfaces_cm(1))) = 1;
    weights(n, missing & (x >= layers.interfaces_cm(end))) = 1;
end
weights = weights./sum(weights, 1);
nodes.weights = weights;
nodes.fixed_charge = layers.net_doping*weights;
end
