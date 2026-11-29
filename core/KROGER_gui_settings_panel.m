function varargout = KROGER_gui_settings_panel(action, varargin)
% Panel of the KROGER calculation windows (KROGER_gui_equilibrium,
% KROGER_gui_sweep) with the settings applied to every point of a 0D
% calculation:
%   - a material setting (KROGER_materials variables, e.g. pO2 or
%     [Te]/([Te]+[Cd])) at one value
%   - fixed element totals (KROGER_set_fixed_element_total)
%   - fixed defect concentrations (KROGER_set_fixed_defect_concentration)
% Use:
%   panel = KROGER_gui_settings_panel('create', parent, position, conditions, defects, settings)
%   [conditions, description] = KROGER_gui_settings_panel('apply', panel, conditions, defects, include_constraints)
%       The tables are what is run: a ticked row is fixed at its value, an
%       unticked row is released (equilibrates), also when the problem had
%       fixed it.  include_constraints false: only the material setting;
%       every element and every listed defect is released (full equilibrium).
%       Default true.
%   KROGER_gui_settings_panel('enable', panel, 'on' or 'off')   (the tables only)
% The defects excluded in the main window (settings.excluded_defect_names)
% are already fixed at zero and are not listed; the element table lists the
% elements of the included defects (and any element the problem fixes).
if strcmp(action, 'create')
    varargout{1} = local_create(varargin{:});
elseif strcmp(action, 'apply')
    [varargout{1}, varargout{2}] = local_apply(varargin{:});
elseif strcmp(action, 'enable')
    panel = varargin{1};
    set(panel.element_table, 'Enable', varargin{2});
    set(panel.defect_table, 'Enable', varargin{2});
else
    error('KROGER_gui_settings_panel: unknown action %s', action)
end
end


function panel = local_create(parent, position, conditions, defects, settings)
panel.handle = uipanel('Parent', parent, 'Title', 'Settings applied to every point', 'Units', 'normalized', 'Position', position);
panel.variables = struct('name', {}, 'units', {}, 'apply', {}, 'default_value', {}, 'default_values', {});
if ~isempty(settings.material)
    panel.variables = settings.material.variables;
end
variable_labels = {'(no material setting)'};
for variable_index = 1:numel(panel.variables)
    variable_labels{end+1} = local_label(panel.variables(variable_index));
end
uicontrol(panel.handle, 'Style', 'text', 'String', 'Material setting', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.91 0.25 0.06]);
panel.variable_menu = uicontrol(panel.handle, 'Style', 'popupmenu', 'String', variable_labels, 'Value', 1, 'Units', 'normalized', 'Position', [0.28 0.91 0.40 0.07], 'Callback', @on_variable);
panel.variable_edit = uicontrol(panel.handle, 'Style', 'edit', 'String', '', 'Units', 'normalized', 'Position', [0.70 0.91 0.28 0.07]);

%% element totals (the elements of the included defects, and fixed ones)
element_names = cellstr(defects.element_names);
num_elements = numel(element_names);
isFixedElement = false(1, num_elements);
if isfield(conditions, 'fixed_conc_flag') && numel(conditions.fixed_conc_flag) == num_elements
    isFixedElement = conditions.fixed_conc_flag(:)' == 1;
end
listed = find(KROGER_elements_in_defects(defects, settings.excluded_defect_names) | isFixedElement);
element_data = cell(numel(listed), 3);
for row = 1:numel(listed)
    element_index = listed(row);
    element_data{row, 1} = element_names{element_index};
    element_data{row, 2} = isFixedElement(element_index);
    element_data{row, 3} = 0;
    if isFixedElement(element_index)
        element_data{row, 3} = conditions.fixed_conc_values(element_index);
    end
end
uicontrol(panel.handle, 'Style', 'text', 'String', 'Fixed element totals (cm^-3)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.83 0.96 0.06]);
panel.element_table = uitable(panel.handle, 'Data', element_data, 'ColumnName', {'element', 'fixed', 'total'}, 'ColumnEditable', [false true true], 'ColumnFormat', {'char', 'logical', 'numeric'}, 'RowName', [], 'Units', 'normalized', 'Position', [0.02 0.50 0.96 0.33]);

%% defect concentrations (the included defects)
defect_names = cellstr(defects.defect_names);
included = find(~ismember(defect_names, settings.excluded_defect_names));
defect_data = cell(numel(included), 3);
for row = 1:numel(included)
    defect_index = included(row);
    defect_data{row, 1} = defect_names{defect_index};
    isFixed = isfield(conditions, 'fixed_defects') && numel(conditions.fixed_defects) == defects.num_defects && conditions.fixed_defects(defect_index) == 1;
    defect_data{row, 2} = isFixed;
    defect_data{row, 3} = 0;
    hasColumn = isFixed && numel(conditions.fixed_defects_concentrations) == defects.num_defects;
    if hasColumn
        defect_data{row, 3} = conditions.fixed_defects_concentrations(defect_index);
    end
end
uicontrol(panel.handle, 'Style', 'text', 'String', 'Fixed defect concentrations (cm^-3, all chargestates)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.43 0.96 0.06]);
panel.defect_table = uitable(panel.handle, 'Data', defect_data, 'ColumnName', {'defect', 'fixed', 'concentration'}, 'ColumnEditable', [false true true], 'ColumnFormat', {'char', 'logical', 'numeric'}, 'RowName', [], 'Units', 'normalized', 'Position', [0.02 0.02 0.96 0.41]);


    function on_variable(~, ~)
        choice = get(panel.variable_menu, 'Value') - 1;
        if choice > 0
            set(panel.variable_edit, 'String', panel.variables(choice).default_value);
        else
            set(panel.variable_edit, 'String', '');
        end
    end

end


function [conditions, description] = local_apply(panel, conditions, defects, include_constraints)
if nargin < 4
    include_constraints = true;
end
parts = {};
choice = get(panel.variable_menu, 'Value') - 1;
if choice > 0
    variable = panel.variables(choice);
    value = KROGER_gui_values(get(panel.variable_edit, 'String'), sprintf('Material setting %s', variable.name), 'one');
    conditions = feval(variable.apply, conditions, defects, value);
    parts{end+1} = sprintf('%s = %g', variable.name, value);
end
element_data = get(panel.element_table, 'Data');
for row = 1:size(element_data, 1)
    element_name = element_data{row, 1};
    isTicked = include_constraints && local_true(element_data{row, 2});
    if isTicked
        total = local_number(element_data{row, 3}, sprintf('Fixed total of %s', element_name));
        conditions = KROGER_set_fixed_element_total(conditions, defects, element_name, total);
        parts{end+1} = sprintf('[%s] = %g', element_name, total);
    elseif local_is_fixed_element(conditions, defects, element_name)
        conditions = KROGER_set_fixed_element_total(conditions, defects, element_name, NaN);
    end
end
defect_data = get(panel.defect_table, 'Data');
for row = 1:size(defect_data, 1)
    defect_name = defect_data{row, 1};
    isTicked = include_constraints && local_true(defect_data{row, 2});
    if isTicked
        concentration = local_number(defect_data{row, 3}, sprintf('Fixed concentration of %s', defect_name));
        conditions = KROGER_set_fixed_defect_concentration(conditions, defects, defect_name, concentration);
        parts{end+1} = sprintf('%s fixed at %g', defect_name, concentration);
    elseif local_is_fixed_defect(conditions, defects, defect_name)
        conditions = KROGER_set_fixed_defect_concentration(conditions, defects, defect_name, NaN);
    end
end
description = strjoin(parts, ', ');
end


function isFixed = local_is_fixed_element(conditions, defects, element_name)
element_index = find(strcmp(cellstr(defects.element_names), element_name), 1);
isFixed = isfield(conditions, 'fixed_conc_flag') && numel(conditions.fixed_conc_flag) >= element_index && conditions.fixed_conc_flag(element_index) == 1;
end


function isFixed = local_is_fixed_defect(conditions, defects, defect_name)
defect_index = find(strcmp(cellstr(defects.defect_names), defect_name), 1);
isFixed = isfield(conditions, 'fixed_defects') && numel(conditions.fixed_defects) >= defect_index && conditions.fixed_defects(defect_index) == 1;
end


function label = local_label(variable)
label = variable.name;
if ~isempty(variable.units)
    label = sprintf('%s (%s)', variable.name, variable.units);
end
end


function isTrue = local_true(value)
% uitable logical cells come back as logical (MATLAB) or numeric (Octave)
isTrue = ~isempty(value) && logical(value(1));
end


function number = local_number(value, label)
% a number typed into a table cell
number = value;
if ischar(value)
    number = str2double(value);
end
if isempty(number) || ~isscalar(number) || ~isfinite(number)
    error('%s: give one number (cm^-3).', label)
end
end
