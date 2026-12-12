function names = defects_db_matrix_fields()
% Fields of defect and reaction databases that are matrices (one row per
% chargestate, defect or reaction) even when there is a single row or
% column; kroger_json_write.m writes them as arrays of rows.
names = {'cs_dm', 'cs_num_each_site', 'cs_D_axes_prefactor', 'cs_D_axes_Eact', 'defect_constituents', 'reactants', 'products', 'r_stoich', 'p_stoich', 'reactant_names', 'product_names'};
end
