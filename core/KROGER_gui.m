function figure_handle = KROGER_gui()
% Main window of KROGER.  Here you define the problem: the material, its
% defect database, the temperatures and the defects to include.  From here
% the calculation windows are launched, each of which runs its calculation
% and then shows and saves the results:
%   KROGER.EQ: 0D full or partial    KROGER_gui_equilibrium (vs temperature):
%   equilibrium (constraints)        full equilibrium, or with fixed element
%                                    totals, fixed defect concentrations and
%                                    material settings (e.g. stoichiometry)
%   KROGER.FQ: full quench           KROGER_gui_equilibrium: equilibrium (with
%                                    the same constraints), then the full
%                                    quench to the quench temperature
%   Variable sweep                   KROGER_gui_sweep: loops over one to three
%                                    input variables (KROGER_loop_calculation),
%                                    results in KROGER_loop_viewer
%   KROGER.SQ: continuous cooling    KROGER_gui_DK(..., 'SQ'): sequential quenching
%                                    through T(t), with precipitates
%   KROGER.DK: defect kinetics       KROGER_gui_DK(..., 'DK'): time evolution with
%                                    generation sources (radiation damage,
%                                    implantation, e-h pairs) and illumination
%   KROGER.D3RP1D: profiles vs depth KROGER_gui_D3RP: 1D drift-diffusion-
%                                    reaction-Poisson anneal of a wafer
%   Open results                     any saved results file, in its window
% Materials are listed in core/KROGER_materials.m.  "Problem from the
% workspace" uses the variables conditions and defects of the base
% workspace (any material).  The defects that are not selected are fixed at
% zero concentration in the 0D calculations and left out of the kinetic
% ones (conditions.kinetic_defect_list); a problem (from the workspace or a
% saved file) whose conditions fix defects at zero shows them unselected.
% "Open problem..." restores the material, database, temperatures and
% selected defects of a problem saved with "Save problem...".
% The thermochemistry G functions (G_*.m, not distributed with KROGER) are
% put on the path from a G_thermo_files folder next to core, or from the
% folder chosen earlier: when "Load the problem" misses a G function, the
% window asks for its folder and keeps it as the MATLAB preference
% KROGER/G_functions_folder (rmpref('KROGER') forgets it).
repo_root = fileparts(fileparts(mfilename('fullpath')));
local_add_G_functions_folder(repo_root);
materials = KROGER_materials();
material_names = [{materials.name} {'Problem from the workspace'}];
conditions = [];
defects = [];
grouping = [];
grouping_file = '';
database_files = {};

figure_handle = figure('Name', 'KROGER', 'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'none', 'Units', 'normalized', 'Position', [0.15 0.1 0.62 0.8]);

%% left: the problem
uicontrol(figure_handle, 'Style', 'text', 'String', 'Material', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.94 0.14 0.03]);
material_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', material_names, 'Value', 1, 'Units', 'normalized', 'Position', [0.17 0.94 0.33 0.035], 'Callback', @on_material);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Defect database', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.895 0.14 0.03]);
database_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {' '}, 'Value', 1, 'Units', 'normalized', 'Position', [0.17 0.895 0.25 0.035]);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Browse...', 'Units', 'normalized', 'Position', [0.425 0.895 0.075 0.035], 'Callback', @on_browse_database);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Temperatures (K)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.85 0.14 0.03]);
temperature_edit = uicontrol(figure_handle, 'Style', 'edit', 'String', '', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.17 0.85 0.33 0.035]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Quench T (K)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.805 0.14 0.03]);
quench_edit = uicontrol(figure_handle, 'Style', 'edit', 'String', '300', 'Units', 'normalized', 'Position', [0.17 0.805 0.08 0.035]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Nd, Na', 'TooltipString', 'Donor and acceptor densities (cm^-3)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.27 0.805 0.07 0.03]);
donor_edit = uicontrol(figure_handle, 'Style', 'edit', 'String', '0', 'TooltipString', 'Nd: donor density (cm^-3)', 'Units', 'normalized', 'Position', [0.34 0.805 0.075 0.035]);
acceptor_edit = uicontrol(figure_handle, 'Style', 'edit', 'String', '0', 'TooltipString', 'Na: acceptor density (cm^-3)', 'Units', 'normalized', 'Position', [0.425 0.805 0.075 0.035]);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Load the problem', 'Units', 'normalized', 'Position', [0.02 0.755 0.48 0.04], 'Callback', @on_load_problem);
elements_text = uicontrol(figure_handle, 'Style', 'text', 'String', 'Elements:', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.715 0.48 0.03]);

uicontrol(figure_handle, 'Style', 'text', 'String', 'Defects to include (selected = included)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.68 0.48 0.03]);
defect_list = uicontrol(figure_handle, 'Style', 'listbox', 'String', {}, 'Max', 2, 'Min', 0, 'Units', 'normalized', 'Position', [0.02 0.27 0.48 0.41], 'Callback', @on_defect_selection);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'All', 'Units', 'normalized', 'Position', [0.02 0.225 0.05 0.037], 'Callback', @on_select_all);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'None', 'Units', 'normalized', 'Position', [0.075 0.225 0.055 0.037], 'Callback', @on_select_none);
pattern_edit = uicontrol(figure_handle, 'Style', 'edit', 'String', 'V_', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.135 0.225 0.12 0.037], 'TooltipString', 'regular expression on the defect names, e.g. ^Sn or Si|H|Fe');
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Add matching', 'Units', 'normalized', 'Position', [0.26 0.225 0.11 0.037], 'Callback', @on_add_matching);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Remove matching', 'Units', 'normalized', 'Position', [0.375 0.225 0.125 0.037], 'Callback', @on_remove_matching);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Defect groups', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.18 0.14 0.03]);
grouping_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'material default groups', 'no groups', 'from a grouping file...'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.17 0.18 0.33 0.035], 'Callback', @on_grouping);
grouping_text = uicontrol(figure_handle, 'Style', 'text', 'String', '', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.14 0.48 0.035]);

uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'To workspace', 'TooltipString', 'Put the problem in the base workspace: conditions, defects, KROGER_gui_settings', 'Units', 'normalized', 'Position', [0.02 0.085 0.115 0.045], 'Callback', @on_to_workspace);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'From workspace', 'TooltipString', 'Use the variables conditions and defects of the base workspace as the problem', 'Units', 'normalized', 'Position', [0.141 0.085 0.115 0.045], 'Callback', @on_from_workspace);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Save problem...', 'TooltipString', 'Save the problem (conditions, defects, material, database, selected defects) as a .mat file', 'Units', 'normalized', 'Position', [0.263 0.085 0.115 0.045], 'Callback', @on_save_problem);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Open problem...', 'TooltipString', 'Open a problem saved with Save problem: its material, database, temperatures and selected defects', 'Units', 'normalized', 'Position', [0.385 0.085 0.115 0.045], 'Callback', @on_load_saved_problem);
status_text = uicontrol(figure_handle, 'Style', 'text', 'String', 'Choose a material and press "Load the problem".', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.01 0.96 0.06]);

%% right: the calculations
uicontrol(figure_handle, 'Style', 'text', 'String', 'Calculations', 'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.55 0.94 0.43 0.03]);
calculation_names = {'KROGER.EQ: 0D full or partial equilibrium (constraints) problems', 'KROGER.FQ: equilibrium + full quench', 'Variable sweep (KROGER.EQ, KROGER.FQ)', 'KROGER.SQ: continuous cooling', 'KROGER.DK: defect kinetics', 'KROGER.D3RP1D: profiles vs depth', 'Open results...'};
calculation_help = {
    'Equilibrium at each temperature: full, or partial with fixed element totals, fixed defect concentrations or a material setting (e.g. pO2).'
    'Equilibrium at each temperature, then defect totals frozen and chargestates/carriers re-equilibrated at the quench T.'
    'Loops over one to three input variables (pO2, dopant totals, stoichiometry, ...), with the viewer for curves and surfaces.'
    'Sequential quenching: cooling from equilibrium through T(t) with reactions, sinks and precipitates (densities, size distributions).'
    'Time evolution with generation sources (radiation damage, implantation, e-h pairs) and illumination (dbt optics), from any initial state.'
    '1D anneal of a wafer: defects, carriers, potential and precipitates as functions of depth and time.'
    'Opens a results file saved by any of these windows.'};
for calculation_index = 1:numel(calculation_names)
    button_bottom = 0.87 - (calculation_index - 1)*0.104;
    uicontrol(figure_handle, 'Style', 'pushbutton', 'String', calculation_names{calculation_index}, 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.55 button_bottom 0.43 0.05], 'Callback', {@on_calculation, calculation_index});
    uicontrol(figure_handle, 'Style', 'text', 'String', calculation_help{calculation_index}, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.55 button_bottom-0.052 0.43 0.05]);
end

on_material();


    %% the problem
    function on_material(~, ~)
        material_index = get(material_menu, 'Value');
        isWorkspace = material_index > numel(materials);
        if isWorkspace
            set(database_menu, 'String', {'(from the workspace)'}, 'Value', 1);
            set(status_text, 'String', 'Put the variables conditions and defects in the base workspace and press "Load the problem".');
            return
        end
        material = materials(material_index);
        for folder_index = 1:numel(material.folders)
            addpath(fullfile(repo_root, material.folders{folder_index}));
        end
        database_files = local_database_files(fullfile(repo_root, material.folders{1}));
        default_index = find(strcmp(database_files, material.default_database));
        if isempty(default_index)
            database_files = [{material.default_database} database_files];
            default_index = 1;
        end
        set(database_menu, 'String', database_files, 'Value', default_index);
        set(temperature_edit, 'String', material.default_T);
        set(status_text, 'String', sprintf('%s: press "Load the problem".', material.name));
    end


    function on_browse_database(~, ~)
        [file_name, path_name] = uigetfile('*.mat', 'KROGER defect database');
        if isequal(file_name, 0)
            return
        end
        database_files{end+1} = fullfile(path_name, file_name);
        set(database_menu, 'String', database_files, 'Value', numel(database_files));
    end


    function on_load_problem(~, ~)
        material_index = get(material_menu, 'Value');
        previous_excluded = local_excluded_names();
        try
            if material_index > numel(materials)
                new_conditions = evalin('base', 'conditions');
                new_defects = evalin('base', 'defects');
            else
                material = materials(material_index);
                T_list = local_temperatures(get(temperature_edit, 'String'));
                database_list = get(database_menu, 'String');
                database_file = database_list{get(database_menu, 'Value')};
                set(status_text, 'String', sprintf('Setting up %s with %s ...', material.name, database_file));
                drawnow
                [new_conditions, new_defects] = feval(material.equilibrium_setup, T_list, database_file);
            end
        catch setup_error
            % a missing thermochemistry G function: ask for its folder, then retry
            missing_function = regexp(setup_error.message, 'Undefined function ''(G_\w+)''', 'tokens', 'once');
            if ~isempty(missing_function) && local_choose_G_functions_folder(missing_function{1})
                on_load_problem();
                return
            end
            set(status_text, 'String', ['Could not load the problem: ' setup_error.message]);
            return
        end
        conditions = new_conditions;
        defects = new_defects;
        if material_index > numel(materials)
            set(temperature_edit, 'String', local_temperature_text(conditions.T_equilibrium));
        end
        show_problem(previous_excluded);
        set(status_text, 'String', sprintf('Loaded: %d defects (%d chargestates), %d elements, %d temperatures.', defects.num_defects, defects.num_cs, defects.num_elements, numel(conditions.T_equilibrium)));
    end


    function show_problem(excluded_names)
        % the loaded problem in the window: its quench T, Nd and Na, the defect
        % list (the defects in excluded_names and those the problem fixes at
        % zero are not selected), its elements and groups
        if isfield(conditions, 'T_fullquench')
            set(quench_edit, 'String', num2str(conditions.T_fullquench));
        end
        if isfield(conditions, 'Nd')
            set(donor_edit, 'String', num2str(conditions.Nd));
        end
        if isfield(conditions, 'Na')
            set(acceptor_edit, 'String', num2str(conditions.Na));
        end
        names = cellstr(defects.defect_names);
        excluded = [cellstr(excluded_names(:)); local_zero_fixed_defects(conditions, defects)];
        set(defect_list, 'String', names, 'Value', find(~ismember(names, excluded)), 'ListboxTop', 1);
        set(elements_text, 'String', ['Elements: ' strjoin(cellstr(defects.element_names), ', ')]);
        update_grouping();
    end


    function on_defect_selection(~, ~)
        update_status_selection();
    end


    function on_select_all(~, ~)
        set(defect_list, 'Value', 1:numel(get(defect_list, 'String')));
        update_status_selection();
    end


    function on_select_none(~, ~)
        set(defect_list, 'Value', []);
        update_status_selection();
    end


    function on_add_matching(~, ~)
        names = get(defect_list, 'String');
        matching = find(~cellfun(@isempty, regexp(names, get(pattern_edit, 'String'), 'once')));
        set(defect_list, 'Value', union(get(defect_list, 'Value'), matching));
        update_status_selection();
    end


    function on_remove_matching(~, ~)
        names = get(defect_list, 'String');
        matching = find(~cellfun(@isempty, regexp(names, get(pattern_edit, 'String'), 'once')));
        set(defect_list, 'Value', setdiff(get(defect_list, 'Value'), matching));
        update_status_selection();
    end


    function update_status_selection()
        num_names = numel(get(defect_list, 'String'));
        set(status_text, 'String', sprintf('%d of %d defects included.', numel(get(defect_list, 'Value')), num_names));
    end


    function on_grouping(~, ~)
        % the grouping menu: the material's default groups, no groups, or a
        % grouping file (chosen here once, used for every problem loaded later)
        if get(grouping_menu, 'Value') == 3
            [file_name, path_name] = uigetfile('*.mat', 'KROGER grouping file (group_together_columns, group_names)');
            if isequal(file_name, 0)
                set(grouping_menu, 'Value', 2);
            else
                grouping_file = fullfile(path_name, file_name);
            end
        end
        update_grouping();
    end


    function update_grouping()
        % the groups of the loaded problem for the choice of the grouping menu
        grouping = [];
        if isempty(defects)
            return
        end
        choice = get(grouping_menu, 'Value');
        material_index = get(material_menu, 'Value');
        if choice == 1 && material_index <= numel(materials) && ~isempty(materials(material_index).group_names)
            grouping = defect_groups_from_patterns(defects, materials(material_index).group_names, materials(material_index).group_patterns);
        elseif choice == 3 && ~isempty(grouping_file)
            grouping = load(grouping_file);
            if max(grouping.group_together_columns(:)) > defects.num_defects
                errordlg('This grouping file refers to defects that are not in the database.', 'KROGER');
                grouping = [];
                set(grouping_menu, 'Value', 2);
            end
        end
        if isempty(grouping)
            set(grouping_text, 'String', 'No defect groups.');
        else
            set(grouping_text, 'String', ['Groups: ' strjoin(cellstr(grouping.group_names), ', ')]);
        end
    end


    function names = local_excluded_names()
        names = {};
        all_names = get(defect_list, 'String');
        if isempty(all_names)
            return
        end
        names = all_names(setdiff(1:numel(all_names), get(defect_list, 'Value')));
    end


    %% the problem as it is run: the loaded problem with the settings of this window
    function [run_conditions, settings] = current_problem()
        run_conditions = conditions;
        run_conditions.T_fullquench = KROGER_gui_values(get(quench_edit, 'String'), 'Quench T (K)', 'one');
        run_conditions.kBT_fullquench = run_conditions.kB*run_conditions.T_fullquench;
        run_conditions.Nd = KROGER_gui_values(get(donor_edit, 'String'), 'Nd (cm^-3)', 'one');
        run_conditions.Na = KROGER_gui_values(get(acceptor_edit, 'String'), 'Na (cm^-3)', 'one');
        % the selection decides which defects are left out: selected defects
        % that the problem fixed at zero are released, the others fixed at zero
        excluded = local_excluded_names();
        released = setdiff(local_zero_fixed_defects(conditions, defects), excluded);
        if ~isempty(released)
            run_conditions = KROGER_set_fixed_defect_concentration(run_conditions, defects, released, NaN);
        end
        if ~isempty(excluded)
            run_conditions = KROGER_set_fixed_defect_concentration(run_conditions, defects, excluded, 0);
        end
        material_index = get(material_menu, 'Value');
        settings.material = [];
        settings.database_file = '';
        if material_index <= numel(materials)
            settings.material = materials(material_index);
            database_list = get(database_menu, 'String');
            settings.database_file = database_list{get(database_menu, 'Value')};
        end
        settings.excluded_defect_names = excluded;
        settings.grouping = grouping;
        settings.repo_root = repo_root;
    end


    function on_calculation(~, ~, calculation_index)
        if calculation_index == numel(calculation_names)
            KROGER_gui_open_results();
            return
        end
        % KROGER.EQ, KROGER.FQ and the sweep run the loaded 0D problem
        needsProblem = calculation_index <= 3;
        if needsProblem && isempty(defects)
            errordlg('Load a problem first.', 'KROGER');
            return
        end
        try
            if needsProblem
                [run_conditions, settings] = current_problem();
            else
                settings = local_kinetic_settings();
            end
        catch input_error
            errordlg(input_error.message, 'KROGER');
            return
        end
        if calculation_index == 1
            KROGER_gui_equilibrium(run_conditions, defects, settings, 'equilibrium');
        elseif calculation_index == 2
            KROGER_gui_equilibrium(run_conditions, defects, settings, 'fullquench');
        elseif calculation_index == 3
            KROGER_gui_sweep(run_conditions, defects, settings);
        elseif calculation_index == 4
            KROGER_gui_DK(settings, 'SQ');
        elseif calculation_index == 5
            KROGER_gui_DK(settings, 'DK');
        else
            addpath(fullfile(repo_root, 'D3RP'));
            KROGER_gui_D3RP(settings);
        end
    end


    function settings = local_kinetic_settings()
        material_index = get(material_menu, 'Value');
        if material_index > numel(materials) || isempty(materials(material_index).kinetic_setup)
            error('The kinetic calculations need a material with a kinetic setup (core/KROGER_materials.m).')
        end
        settings.material = materials(material_index);
        settings.database_file = '';
        settings.excluded_defect_names = local_excluded_names();
        settings.grouping = grouping;
        settings.repo_root = repo_root;
    end


    %% the problem to and from the workspace and files
    function on_to_workspace(~, ~)
        if isempty(defects)
            errordlg('Load a problem first.', 'KROGER');
            return
        end
        [run_conditions, settings] = current_problem();
        assignin('base', 'conditions', run_conditions);
        assignin('base', 'defects', defects);
        assignin('base', 'KROGER_gui_settings', settings);
        set(status_text, 'String', 'The problem is in the workspace as conditions, defects and KROGER_gui_settings (edit them and use "Workspace to problem").');
    end


    function on_from_workspace(~, ~)
        set(material_menu, 'Value', numel(material_names));
        on_material();
        on_load_problem();
    end


    function on_save_problem(~, ~)
        if isempty(defects)
            errordlg('Load a problem first.', 'KROGER');
            return
        end
        [file_name, path_name] = uiputfile('*.mat', 'Save the KROGER problem');
        if isequal(file_name, 0)
            return
        end
        [run_conditions, settings] = current_problem();
        conditions_saved = run_conditions;
        save(fullfile(path_name, file_name), 'conditions_saved', 'defects', 'settings', '-v7');
        set(status_text, 'String', ['Saved ' fullfile(path_name, file_name)]);
    end


    function on_load_saved_problem(~, ~)
        [file_name, path_name] = uigetfile('*.mat', 'KROGER problem saved by this window');
        if isequal(file_name, 0)
            return
        end
        loaded = load(fullfile(path_name, file_name));
        if ~isfield(loaded, 'conditions_saved') || ~isfield(loaded, 'defects')
            errordlg('This file is not a problem saved by the KROGER window.', 'KROGER');
            return
        end
        saved_settings = struct();
        if isfield(loaded, 'settings')
            saved_settings = loaded.settings;
        end
        % the material of the saved problem, when it is one of KROGER_materials,
        % so that its material settings (e.g. pO2), groups and kinetic
        % calculations are available; otherwise a problem from the workspace
        material_index = numel(material_names);
        if isfield(saved_settings, 'material') && ~isempty(saved_settings.material)
            match = find(strcmp({materials.name}, saved_settings.material.name), 1);
            if ~isempty(match)
                material_index = match;
            end
        end
        set(material_menu, 'Value', material_index);
        on_material();
        hasDatabase = material_index <= numel(materials) && isfield(saved_settings, 'database_file') && ~isempty(saved_settings.database_file);
        if hasDatabase
            database_index = find(strcmp(database_files, saved_settings.database_file), 1);
            if isempty(database_index)
                database_files{end+1} = saved_settings.database_file;
                database_index = numel(database_files);
            end
            set(database_menu, 'String', database_files, 'Value', database_index);
        end
        saved_excluded = {};
        if isfield(saved_settings, 'excluded_defect_names')
            saved_excluded = saved_settings.excluded_defect_names;
        end
        conditions = loaded.conditions_saved;
        defects = loaded.defects;
        set(temperature_edit, 'String', local_temperature_text(conditions.T_equilibrium));
        show_problem(saved_excluded);
        set(status_text, 'String', sprintf('Loaded the saved problem %s: %d of %d defects included, %d temperatures. ("Load the problem" sets the material up afresh.)', file_name, numel(get(defect_list, 'Value')), defects.num_defects, numel(conditions.T_equilibrium)));
    end

end


function files = local_database_files(folder)
% the .mat files of a folder that hold a defect database (a variable defects)
listing = dir(fullfile(folder, '*.mat'));
files = {};
for file_index = 1:numel(listing)
    variables = whos('-file', fullfile(folder, listing(file_index).name));
    if any(strcmp({variables.name}, 'defects'))
        files{end+1} = listing(file_index).name;
    end
end
end


function local_add_G_functions_folder(repo_root)
% the folders of the thermochemistry G functions: G_thermo_files next to
% core, and the folder chosen earlier (preference KROGER/G_functions_folder)
folders = {fullfile(repo_root, 'G_thermo_files')};
if ispref('KROGER', 'G_functions_folder')
    folders{end+1} = getpref('KROGER', 'G_functions_folder');
end
path_entries = strsplit(path, pathsep);
for folder_index = 1:numel(folders)
    folder = folders{folder_index};
    isOnPath = any(strcmpi(path_entries, folder));
    if exist(folder, 'dir') == 7 && ~isOnPath
        addpath(folder);
    end
end
end


function isAdded = local_choose_G_functions_folder(function_name)
% asks for the folder holding the missing G function, adds it to the path
% and remembers it for the next sessions
isAdded = false;
start_folder = userpath;
if isempty(start_folder)
    start_folder = pwd;
end
folder = uigetdir(start_folder, sprintf('Folder with the thermochemistry G functions (%s.m is missing)', function_name));
if isequal(folder, 0)
    return
end
if exist(fullfile(folder, [function_name '.m']), 'file') ~= 2
    errordlg(sprintf('%s.m is not in %s.', function_name, folder), 'KROGER');
    return
end
addpath(folder);
setpref('KROGER', 'G_functions_folder', folder);
isAdded = true;
end


function T_list = local_temperatures(text)
% the temperatures of the problem: a MATLAB expression such as 2100:-100:500
T_list = KROGER_gui_values(text, 'Temperatures (K)');
if any(T_list <= 0)
    error('Temperatures (K): "%s" gives temperatures at or below 0 K.', text)
end
end


function text = local_temperature_text(T_list)
% temperatures as an expression: first:step:last when they are evenly spaced
T_list = T_list(:)';
text = mat2str(T_list, 6);
if numel(T_list) < 3
    return
end
step = T_list(2) - T_list(1);
isEven = step ~= 0 && all(abs(diff(T_list) - step) <= 1e-9*max(abs(T_list)));
if isEven
    text = sprintf('%g:%g:%g', T_list(1), step, T_list(end));
end
end


function names = local_zero_fixed_defects(conditions, defects)
% the defects that a problem fixes at zero concentration (= leaves out), at
% every temperature for T-dependent fixed concentrations
names = cell(0, 1);
num_defects = defects.num_defects;
hasFixed = isfield(conditions, 'fixed_defects') && numel(conditions.fixed_defects) == num_defects && isfield(conditions, 'fixed_defects_concentrations');
if ~hasFixed
    return
end
concentrations = conditions.fixed_defects_concentrations;
if numel(concentrations) == num_defects
    isZero = concentrations(:) == 0;
elseif size(concentrations, 2) == num_defects
    isZero = all(concentrations == 0, 1)';
else
    return
end
all_names = cellstr(defects.defect_names);
names = all_names(conditions.fixed_defects(:) == 1 & isZero);
names = names(:);
end
