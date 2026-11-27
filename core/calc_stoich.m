function [ratio_stoich, element_totals] = calc_stoich(solution, conditions, defects)
% Element totals and stoichiometry of a KROGER solution, for any material.
%   element_totals (rows of solution.cs x num_elements, cm^-3): atoms of
%       every element, sum over chargestates of cs_dm*concentration, plus
%       the atoms of the perfect host lattice for the host elements
%   ratio_stoich: [x, N_1/n_FU, N_2/n_FU, ...] with N_k the totals of the
%       host elements, n_FU the formula-unit density and x the fraction of
%       the last host element among all host atoms (e.g. O/(Ga+O) in Ga2O3)
% The host crystal is described in conditions (set in the material script):
%   conditions.host_element_names = {'Ga', 'O'};
%   conditions.host_element_sites = {[1 2], [3 4 5]};
% (sublattice indices into conditions.num_sites; each listed sublattice holds
% one atom per formula unit, so n_FU is their mean site density).  Without
% these fields only the defect contributions are returned and ratio_stoich
% is NaN.
element_totals = solution.cs*defects.cs_dm;
num_rows = size(element_totals, 1);
hasHost = isfield(conditions, 'host_element_names') && isfield(conditions, 'host_element_sites');
if ~hasHost
    ratio_stoich = NaN(num_rows, 1);
    return
end
num_host = numel(conditions.host_element_names);
host_totals = zeros(num_rows, num_host);
all_sites = [];
for k = 1:num_host
    element_index = find(strcmp(cellstr(defects.element_names), conditions.host_element_names{k}));
    if isempty(element_index)
        error('calc_stoich: host element %s is not in the defect database', conditions.host_element_names{k})
    end
    sites = conditions.host_element_sites{k};
    element_totals(:, element_index) = element_totals(:, element_index) + sum(conditions.num_sites(sites));
    host_totals(:, k) = element_totals(:, element_index);
    all_sites = [all_sites sites(:)'];
end
n_formula_unit = mean(conditions.num_sites(all_sites));
x_last = host_totals(:, end)./sum(host_totals, 2);
ratio_stoich = [x_last, host_totals/n_formula_unit];
end
