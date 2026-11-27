function conditions = KROGER_set_fixed_defect_concentration(conditions, defects, defect_names, concentrations)
% Fixes the total concentration of one or more defects of a KROGER problem
% (summed over their chargestates, cm^-3); the chargestates share it by
% their Boltzmann factors at the Fermi level of the solution.
%   defect_names     a defect name or a cell array of names
%   concentrations   cm^-3, one per defect (a scalar is used for all);
%                    0 removes the defect from the calculation;
%                    NaN releases the defect again (it equilibrates)
% Works with T-independent fixed concentrations (fixed_defects_concentrations
% a column, one entry per defect) and with T-dependent ones (one row per
% temperature: the value is set at every temperature).  Usable as the
% apply function of a loop variable in KROGER_loop_calculation.
defect_names = cellstr(defect_names);
if isscalar(concentrations)
    concentrations = concentrations*ones(1, numel(defect_names));
end
all_names = cellstr(defects.defect_names);
num_defects = defects.num_defects;
if ~isfield(conditions, 'fixed_defects') || numel(conditions.fixed_defects) ~= num_defects
    conditions.fixed_defects = zeros(num_defects, 1);
end
conditions.fixed_defects = conditions.fixed_defects(:);
hasColumn = isfield(conditions, 'fixed_defects_concentrations') && isequal(size(conditions.fixed_defects_concentrations), [num_defects 1]);
hasRows = isfield(conditions, 'fixed_defects_concentrations') && size(conditions.fixed_defects_concentrations, 2) == num_defects && size(conditions.fixed_defects_concentrations, 1) == conditions.num_T_equilibrium;
if ~hasColumn && ~hasRows
    conditions.fixed_defects_concentrations = zeros(num_defects, 1);
    hasColumn = true;
end
for defect_index = 1:numel(defect_names)
    column = find(strcmp(all_names, defect_names{defect_index}));
    if isempty(column)
        error('KROGER_set_fixed_defect_concentration: defect %s is not in the database', defect_names{defect_index})
    end
    value = concentrations(defect_index);
    isReleased = isnan(value);
    conditions.fixed_defects(column) = ~isReleased;
    if isReleased
        value = 0;
    end
    if hasColumn
        conditions.fixed_defects_concentrations(column) = value;
    else
        conditions.fixed_defects_concentrations(:, column) = value;
    end
end
conditions.num_fixed_defects = sum(conditions.fixed_defects);
end
