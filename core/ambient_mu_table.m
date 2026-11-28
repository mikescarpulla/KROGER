function mu_table = ambient_mu_table(T_grid, ambient, conditions, defects)
% Table of the ambient element chemical potentials (eV) vs temperature, for
% conditions.DK_mu of KROGER.DK (or SQ_mu of KROGER.SQ): row k is the ambient function
% conditions.ambient_mu_function (see D3RP_surface_bc) evaluated at
% T_grid(k) and the ambient value (e.g. pO2 for D3RP_Ga2O3_ambient_mu).
% Elements the ambient does not set are absent (-Inf); elements listed in
% conditions.fixed_element_names keep their totals (NaN).
num_T = numel(T_grid);
mu_table = -Inf(num_T, defects.num_elements);
for k = 1:num_T
    mu = feval(conditions.ambient_mu_function, T_grid(k), ambient, conditions, defects);
    mu = reshape(mu, 1, defects.num_elements);
    set_by_ambient = ~isnan(mu);
    mu_table(k, set_by_ambient) = mu(set_by_ambient);
end
hasFixed = isfield(conditions, 'fixed_element_names');
if hasFixed
    for k = 1:numel(conditions.fixed_element_names)
        element_index = strcmp(defects.element_names, conditions.fixed_element_names{k});
        mu_table(:, element_index) = NaN;
    end
end
end
