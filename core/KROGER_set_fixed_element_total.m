function conditions = KROGER_set_fixed_element_total(conditions, defects, element_names, totals)
% Fixes the total concentration of one or more elements of a KROGER problem
% (the sum over all defects of dm*N, cm^-3), solved with the
% fixed-composition Newton solver (core/README_fixed_composition.md).
%   element_names  an element name ('Sn') or a cell array of names
%   totals         cm^-3, one per element; NaN releases the element again
%                  (its chemical potential is then the one in muT_equilibrium)
% The element's starting chemical potential is the one in
% conditions.muT_equilibrium (e.g. -30 eV for an absent impurity).  Usable as
% the apply function of a loop variable in KROGER_loop_calculation:
%   apply = @(conditions, defects, value) KROGER_set_fixed_element_total(conditions, defects, 'Sn', value)
element_names = cellstr(element_names);
all_names = cellstr(defects.element_names);
if ~isfield(conditions, 'fixed_conc_flag') || numel(conditions.fixed_conc_flag) ~= defects.num_elements
    conditions.fixed_conc_flag = zeros(1, defects.num_elements);
end
if ~isfield(conditions, 'fixed_conc_values') || numel(conditions.fixed_conc_values) ~= defects.num_elements
    conditions.fixed_conc_values = zeros(1, defects.num_elements);
end
for element_index = 1:numel(element_names)
    column = find(strcmp(all_names, element_names{element_index}));
    if isempty(column)
        error('KROGER_set_fixed_element_total: element %s is not in the database', element_names{element_index})
    end
    if isnan(totals(element_index))
        conditions.fixed_conc_flag(column) = 0;
        conditions.fixed_conc_values(column) = 0;
    else
        conditions.fixed_conc_flag(column) = 1;
        conditions.fixed_conc_values(column) = totals(element_index);
    end
end
conditions.indices_of_fixed_elements = find(conditions.fixed_conc_flag == 1);
conditions.num_fixed_elements = numel(conditions.indices_of_fixed_elements);
if conditions.num_fixed_elements > 0
    conditions.search_method_flag = 'Newton';
end
end
