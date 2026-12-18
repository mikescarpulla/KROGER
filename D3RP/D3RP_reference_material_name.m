function name = D3RP_reference_material_name(conditions)
% The name of the reference material: the material at the back face of the
% last layer that is not an insulator (the layer whose bulk Fermi level is
% the reference of the energies).
source = conditions.layers;
for k = numel(source):-1:1
    if iscell(source)
        layer = source{k};
    else
        layer = source(k);
    end
    isInsulator = isfield(layer, 'insulator_flag') && strcmp(layer.insulator_flag, 'On');
    if ~isInsulator
        names = D3RP_layer_material_names(layer, k);
        name = names{end};
        return
    end
end
error('conditions.layers: every layer is an insulator; one needs to be a semiconductor')
end
