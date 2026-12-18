function D3RP_material_check_resolved(conditions)
% Refuses layers that name materials in conditions not built by
% D3RP_material_conditions.m for this T_anneal.
if ~D3RP_layers_name_materials(conditions)
    return
end
hasT = isfield(conditions, 'layer_materials_T_K') && ~isempty(conditions.layer_materials_T_K);
if ~hasT
    error('the layers name materials: build the conditions of the run with D3RP_material_conditions(conditions, materials)')
end
T = conditions.layer_materials_T_K;
if abs(T - conditions.T_anneal(1)) > 1e-12*T
    error('the layer bands of these conditions were built for %g K and T_anneal is %g K: build them again with D3RP_material_conditions(conditions, materials)', T, conditions.T_anneal(1))
end
end
