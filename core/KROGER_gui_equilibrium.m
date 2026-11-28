function figure_handle = KROGER_gui_equilibrium(conditions, defects, settings, mode)
% Window for the 0D KROGER calculations vs temperature, launched from
% KROGER_gui:
%   mode 'equilibrium'   full equilibrium at every temperature
%   mode 'fullquench'    full equilibrium, then the full quench of every
%                        temperature to the quench temperature
%   mode 'constrained'   equilibrium (and full quench) with fixed element
%                        totals, fixed defect concentrations and/or a
%                        material setting (KROGER_gui_settings_panel)
% conditions, defects: the complete problem from the main window (the
% defects left out there are already fixed at zero); settings: from
% KROGER_gui (material, grouping, excluded defects).
% The calculation is a KROGER_loop_calculation without loop variables, so
% the results are saved in the same format as a sweep and are shown (and
% reduced to curves, saved as .mat or text) in KROGER_loop_viewer.  The
% full equilibrium modes release every fixed element total and fixed defect
% concentration of the problem (except the defects left out in the main
% window); the constrained mode runs the fixed values ticked in the tables.
% The results file starts in the current folder, or in the MATLAB user
% folder when the current folder cannot be written to.
mode_names = {'Full equilibrium', 'Full equilibrium + full quench', 'Constrained equilibrium (+ full quench)'};
mode_index = find(strcmp({'equilibrium', 'fullquench', 'constrained'}, mode));
material_name = 'problem from the workspace';
if ~isempty(settings.material)
    material_name = settings.material.name;
end
figure_handle = figure('Name', ['KROGER: ' mode_names{mode_index}], 'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'none', 'Units', 'normalized', 'Position', [0.2 0.12 0.5 0.75]);
info = sprintf('%s, %s: %d temperatures (%g to %g K), %d of %d defects included, quench to %g K', material_name, settings.database_file, numel(conditions.T_equilibrium), max(conditions.T_equilibrium), min(conditions.T_equilibrium), defects.num_defects - numel(settings.excluded_defect_names), defects.num_defects, conditions.T_fullquench);
uicontrol(figure_handle, 'Style', 'text', 'String', info, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.93 0.96 0.05]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Calculation', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.885 0.15 0.035]);
mode_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', mode_names, 'Value', mode_index, 'Units', 'normalized', 'Position', [0.18 0.885 0.50 0.04], 'Callback', @on_mode);
panel = KROGER_gui_settings_panel('create', figure_handle, [0.02 0.17 0.96 0.70], conditions, defects, settings);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Results file', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.11 0.15 0.035]);
file_edit = uicontrol(figure_handle, 'Style', 'edit', 'String', KROGER_results_file('default', 'KROGER_results.mat'), 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.18 0.11 0.65 0.04]);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Browse...', 'Units', 'normalized', 'Position', [0.84 0.11 0.14 0.04], 'Callback', @on_browse);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Run and show the results', 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.02 0.055 0.96 0.045], 'Callback', @on_run);
status_text = uicontrol(figure_handle, 'Style', 'text', 'String', '', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.005 0.96 0.045]);
on_mode();


    function on_mode(~, ~)
        if get(mode_menu, 'Value') == 3
            KROGER_gui_settings_panel('enable', panel, 'on');
        else
            KROGER_gui_settings_panel('enable', panel, 'off');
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
        chosen_mode = get(mode_menu, 'Value');
        run_conditions = conditions;
        description = '';
        try
            isConstrained = chosen_mode == 3;
            [run_conditions, description] = KROGER_gui_settings_panel('apply', panel, run_conditions, defects, isConstrained);
            KROGER_results_file('check', get(file_edit, 'String'));
        catch input_error
            errordlg(input_error.message, 'KROGER');
            return
        end
        options.fullquench_flag = 'Off';
        if chosen_mode >= 2
            options.fullquench_flag = 'On';
        end
        options.grouping = settings.grouping;
        options.save_file = get(file_edit, 'String');
        options.quiet_flag = 'On';
        set(status_text, 'String', 'Running...');
        drawnow
        if isempty(description)
            description = 'no extra settings';
        end
        try
            results = KROGER_loop_calculation(run_conditions, defects, [], options);
        catch run_error
            set(status_text, 'String', ['The calculation failed: ' run_error.message]);
            return
        end
        if ~all(results.ok(:))
            set(status_text, 'String', ['The calculation failed: ' results.messages{1}]);
            return
        end
        set(status_text, 'String', sprintf('Done (%s). Saved to %s', description, options.save_file));
        KROGER_loop_viewer(options.save_file);
    end

end

