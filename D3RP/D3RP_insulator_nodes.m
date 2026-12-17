function insulator = D3RP_insulator_nodes(conditions, x)
% The nodes and faces of the insulator layers (conditions.layers
% insulator_flag 'On', D3RP_layers.m) of a mesh with nodes x (cm), or []
% without insulator layers.  A node belongs to a layer as in the band
% profile (D3RP_band_profile.m): the node on an interface belongs to the
% front layer, so an insulator in front of a semiconductor leaves the
% semiconductor's surface one mesh step (conditions.mesh_h0_nm) behind the
% interface.
% Returns a struct with
%   nodes  (1 x J logical) true at a node of an insulator layer: it holds no
%          species (D3RP_assemble.m)
%   faces  (1 x J-1 logical) true at a face that touches such a node: no
%          species crosses it
% Python twin: pyKROGER/src/pykroger/d3rp/layers.py (insulator_nodes).
insulator = [];
layer_info = D3RP_layers(conditions);
if isempty(layer_info) || ~any(layer_info.insulator)
    return
end
x = x(:)';
J = numel(x);
interfaces = layer_info.interfaces_cm;
tolerance = 1e-9*interfaces(end);
nodes = false(1, J);
for j = 1:J
    k = find(x(j) <= interfaces(2:end) + tolerance, 1);
    if isempty(k)
        k = layer_info.count;
    end
    nodes(j) = layer_info.insulator(k);
end
insulator.nodes = nodes;
insulator.faces = nodes(1:J-1) | nodes(2:J);
end
