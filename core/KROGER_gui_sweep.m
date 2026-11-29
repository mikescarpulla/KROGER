function figure_handle = KROGER_gui_sweep(conditions, defects, settings)
% Window that sets up and runs a KROGER variable sweep
% (KROGER_loop_calculation) over one to three input variables, launched
% from KROGER_gui.  The results (one dimension per variable, after the
% temperature) are saved and opened in KROGER_loop_viewer, where curves and
% surfaces are extracted, plotted and saved.  "Analyze saved results..."
% opens the viewer on an earlier sweep.
% Loop variables (outermost first), each with its values as a MATLAB
% expression (e.g. logspace(-8, 0, 9) or [1e16 1e17 1e18]):
%   material variables of KROGER_materials (pO2 for Ga2O3, [Te]/([Te]+[Cd])
%     for CdTe, ...)
%   element total     the total of one element (fixed-composition solver)
%   defect concentration   the total of one defect (all its chargestates)
%   Nd, Na            shallow donor and acceptor densities
% The settings in the panel below (material setting, fixed totals and
% concentrations) apply to every point; a loop variable overrides them.
% The results file starts in the current folder, or in the MATLAB user
% folder when the current folder cannot be written to.
num_rows = 3;
kinds = {'(not used)'};
kind_codes = {'none'};
variables = struct('name', {}, 'units', {}, 'apply', {}, 'default_value', {}, 'default_values', {});
if ~isempty(settings.material)
    variables = settings.material.variables;
end
for variable_index = 1:numel(variables)
    kinds{end+1} = variables(variable_index).name;
    kind_codes{end+1} = sprintf('material %d', variable_index);
end
kinds = [kinds {'element total', 'defect concentration', 'donor density Nd', 'acceptor density Na'}];
kind_codes = [kind_codes {'element', 'defect', 'Nd', 'Na'}];
element_names = cellstr(defects.element_names);
% only the elements of the included defects can be looped as element totals
element_names = element_names(KROGER_elements_in_defects(defects, settings.excluded_defect_names));
defect_names = cellstr(defects.defect_names);
included_defect_names = defect_names(~ismember(defect_names, settings.excluded_defect_names));

figure_handle = figure('Name', 'KROGER: variable sweep', 'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'none', 'Units', 'normalized', 'Position', [0.2 0.08 0.5 0.84]);
material_name = 'problem from the workspace';
if ~isempty(settings.material)
    material_name = settings.material.name;
end
info = sprintf('%s: temperatures %s K (set in the main window), %d of %d defects included', material_name, mat2str(conditions.T_equilibrium), numel(included_defect_names), numel(defect_names));
uicontrol(figure_handle, 'Style', 'text', 'String', info, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.945 0.96 0.045]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Loop variables (first = outermost)', 'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.91 0.96 0.03]);
row_controls = struct('kind', {}, 'target', {}, 'values', {});
for row_index = 1:num_rows
    row_bottom = 0.87 - (row_index - 1)*0.045;
    row_controls(row_index).kind = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', kinds, 'Value', 1, 'Units', 'normalized', 'Position', [0.02 row_bottom 0.26 0.04], 'Callback', {@on_kind, row_index});
    row_controls(row_index).target = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'-'}, 'Value', 1, 'Enable', 'off', 'Units', 'normalized', 'Position', [0.29 row_bottom 0.26 0.04]);
    row_controls(row_index).values = uicontrol(figure_handle, 'Style', 'edit', 'String', '', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.56 row_bottom 0.42 0.04], 'TooltipString', 'values: a MATLAB expression');
end
fullquench_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', sprintf('also the full quench to %g K', conditions.T_fullquench), 'Value', 1, 'Units', 'normalized', 'Position', [0.02 0.735 0.45 0.035]);
panel = KROGER_gui_settings_panel('create', figure_handle, [0.02 0.17 0.96 0.56], conditions, defects, settings);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Results file', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.115 0.15 0.035]);
file_edit = uicontrol(figure_handle, 'Style', 'edit', 'String', KROGER_results_file('default', 'KROGER_sweep_results.mat'), 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.18 0.115 0.65 0.04]);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Browse...', 'Units', 'normalized', 'Position', [0.84 0.115 0.14 0.04], 'Callback', @on_browse);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Run the sweep and analyze it', 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.02 0.06 0.62 0.045], 'Callback', @on_run);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Analyze saved results...', 'Units', 'normalized', 'Position', [0.66 0.06 0.32 0.045], 'Callback', @on_analyze);
status_text = uicontrol(figure_handle, 'Style', 'text', 'String', '', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.005 0.96 0.05]);
if ~isempty(variables)
    set(row_controls(1).kind, 'Value', 2);
    on_kind([], [], 1);
end


    function on_kind(~, ~, row)
        code = kind_codes{get(row_controls(row).kind, 'Value')};
        set(row_controls(row).target, 'Enable', 'off', 'String', {'-'}, 'Value', 1);
        if strcmp(code, 'element')
            set(row_controls(row).target, 'Enable', 'on', 'String', element_names, 'Value', 1);
            set(row_controls(row).values, 'String', '[1e16 1e17 1e18]');
        elseif strcmp(code, 'defect')
            set(row_controls(row).target, 'Enable', 'on', 'String', included_defect_names, 'Value', 1);
            set(row_controls(row).values, 'String', '[1e15 1e16 1e17]');
        elseif strcmp(code, 'Nd') || strcmp(code, 'Na')
            set(row_controls(row).values, 'String', 'logspace(15, 18, 4)');
        elseif strncmp(code, 'material', 8)
            set(row_controls(row).values, 'String', variables(sscanf(code, 'material %d')).default_values);
        else
            set(row_controls(row).values, 'String', '');
        end
    end


    function loop_variables = read_loop_variables()
        loop_variables = struct('name', {}, 'units', {}, 'values', {}, 'apply', {}, 'field', {}, 'index', {});
        for row = 1:num_rows
            code = kind_codes{get(row_controls(row).kind, 'Value')};
            if strcmp(code, 'none')
                continue
            end
            values = KROGER_gui_values(get(row_controls(row).values, 'String'), sprintf('Loop variable %d (%s)', row, kinds{get(row_controls(row).kind, 'Value')}));
            entry = struct('name', '', 'units', '', 'values', values(:)', 'apply', [], 'field', '', 'index', []);
            targets = get(row_controls(row).target, 'String');
            target = targets{get(row_controls(row).target, 'Value')};
            if strcmp(code, 'element')
                entry.name = sprintf('%s total', target);
                entry.units = 'cm^-3';
                entry.apply = local_handle('KROGER_set_fixed_element_total', target);
            elseif strcmp(code, 'defect')
                entry.name = target;
                entry.units = 'cm^-3';
                entry.apply = local_handle('KROGER_set_fixed_defect_concentration', target);
            elseif strcmp(code, 'Nd') || strcmp(code, 'Na')
                entry.name = code;
                entry.units = 'cm^-3';
                entry.field = code;
            else
                variable = variables(sscanf(code, 'material %d'));
                entry.name = variable.name;
                entry.units = variable.units;
                entry.apply = str2func(variable.apply);
            end
            loop_variables(end+1) = entry;
        end
        if isempty(loop_variables)
            error('Choose at least one loop variable.')
        end
    end


    function on_browse(~, ~)
        [file_name, path_name] = uiputfile('*.mat', 'Results file');
        if isequal(file_name, 0)
            return
        end
        set(file_edit, 'String', fullfile(path_name, file_name));
    end


    function on_run(~, ~)
        try
            loop_variables = read_loop_variables();
            [run_conditions, description] = KROGER_gui_settings_panel('apply', panel, conditions, defects);
            KROGER_results_file('check', get(file_edit, 'String'));
        catch input_error
            errordlg(input_error.message, 'KROGER');
            return
        end
        options.fullquench_flag = 'Off';
        if get(fullquench_box, 'Value') == 1
            options.fullquench_flag = 'On';
        end
        options.grouping = settings.grouping;
        options.save_file = get(file_edit, 'String');
        options.quiet_flag = 'Off';
        num_points = prod(cellfun(@numel, {loop_variables.values}));
        set(status_text, 'String', sprintf('Running %d points x %d temperatures (progress in the command window)...', num_points, numel(run_conditions.T_equilibrium)));
        drawnow
        if isempty(description)
            description = 'no extra settings';
        end
        try
            results = KROGER_loop_calculation(run_conditions, defects, loop_variables, options);
        catch run_error
            set(status_text, 'String', ['The sweep failed: ' run_error.message]);
            return
        end
        set(status_text, 'String', sprintf('Done: %d of %d points solved (%s). Saved to %s', sum(results.ok(:)), numel(results.ok), description, options.save_file));
        KROGER_loop_viewer(options.save_file);
    end


    function on_analyze(~, ~)
        KROGER_loop_viewer();
    end

end


function handle = local_handle(function_name, target)
% apply function of a loop variable with the target name written into it,
% so that the saved results (func2str) show which element or defect was looped
quoted = strrep(target, '''', '''''');
handle = str2func(sprintf('@(loop_conditions, loop_defects, value) %s(loop_conditions, loop_defects, ''%s'', value)', function_name, quoted));
end
