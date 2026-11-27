function point_conditions = KROGER_loop_apply_values(conditions, defects, loop_variables, loop_index)
% Applies one combination of loop-variable values to a complete KROGER
% problem.  loop_index(k) selects loop_variables(k).values(loop_index(k)).
% Each loop variable is applied in order, in one of two ways:
%   apply: a function handle  conditions = apply(conditions, defects, value)
%          for values that need more than one field changed (e.g. a pO2
%          that sets mu_Ga and mu_O through the thermochemistry)
%   field: the name of a conditions field set to the value, with optional
%          index: the element(s) of that field to set (e.g. field
%          'fixed_conc_values', index = the Sn column)
point_conditions = conditions;
for variable_index = 1:numel(loop_variables)
    variable = loop_variables(variable_index);
    value = variable.values(loop_index(variable_index));
    hasApply = isfield(variable, 'apply') && ~isempty(variable.apply);
    hasIndex = isfield(variable, 'index') && ~isempty(variable.index);
    if hasApply
        point_conditions = variable.apply(point_conditions, defects, value);
    elseif hasIndex
        field_value = point_conditions.(variable.field);
        field_value(variable.index) = value;
        point_conditions.(variable.field) = field_value;
    else
        point_conditions.(variable.field) = value;
    end
end
end
