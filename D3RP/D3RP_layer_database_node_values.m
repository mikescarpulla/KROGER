function values = D3RP_layer_database_node_values(model, node_layer)
% The per-node arrays of the layer databases ([] without them):
% species_absent (Ns x J), shift_g and shift_lnN (Ns x J, the differences
% of each layer's database against the model), D_depth (Ns x J) and
% rxn_active (R x J); node_layer (1 x J) is the layer of each node.
% Python twin: pyKROGER/src/pykroger/d3rp/layer_databases.py (node_values).
values = [];
if ~isfield(model, 'layer_species') || isempty(model.layer_species)
    return
end
layer_values = model.layer_species;
values.species_absent = ~layer_values.present(:, node_layer);
values.shift_g = layer_values.dg(:, node_layer);
values.shift_lnN = layer_values.dlnN(:, node_layer);
values.D_depth = layer_values.D_depth(:, node_layer);
values.rxn_active = layer_values.rxn_active(:, node_layer);
end
