function figure_handle = KROGER_gui()
% Main window of KROGER.  Here you define the problem: the material, its
% defect database, the temperatures and the defects to include.  From here
% the calculation windows are launched, each of which runs its calculation
% and then shows and saves the results:
%   KROGER.EQ: full equilibrium      KROGER_gui_equilibrium (vs temperature)
%   KROGER.FQ: full quench           KROGER_gui_equilibrium: equilibrium, then
%                                    the full quench to the quench temperature
%   Constrained equilibrium          KROGER_gui_equilibrium with fixed element
%                                    totals, fixed defect concentrations and
%                                    material settings (e.g. stoichiometry)
%   Variable sweep                   KROGER_gui_sweep: loops over one to three
%                                    input variables (KROGER_loop_calculation),
%                                    results in KROGER_loop_viewer
%   KROGER.SQ: continuous cooling    KROGER_gui_DK(..., 'SQ'): sequential quenching
%                                    through T(t), with precipitates
%   KROGER.DK: defect kinetics       KROGER_gui_DK(..., 'DK'): time evolution with
%                                    generation sources (radiation damage,
%                                    implantation, e-h pairs) and illumination
%   D3RP: profiles vs depth          KROGER_gui_D3RP: 1D drift-diffusion-
%                                    reaction-Poisson anneal of a wafer
%   Open results                     any saved results file, in its window
% Materials are listed in core/KROGER_materials.m.  "Problem from the
% workspace" uses the variables conditions and defects of the base
% workspace (any material).  The defects that are not selected are fixed at
% zero concentration in the 0D calculations and left out of the kinetic
% ones (conditions.kinetic_defect_list).
repo_root = fileparts(fileparts(mfilename('fullpath')));
materials = KROGER_materials();
material_names = [{materials.name} {'Problem from the workspace'}];
conditions = [];
defects = [];
grouping = [];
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
uicontrol(figure_handle, 'Style', 'text', 'String', 'Nd, Na (cm^-3)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.26 0.805 0.09 0.03]);
donor_edit = uicontrol(figure_handle, 'Style', 'edit', 'String', '0', 'Units', 'normalized', 'Position', [0.35 0.805 0.07 0.035]);
acceptor_edit = uicontrol(figure_handle, 'Style', 'edit', 'String', '0', 'Units', 'normalized', 'Position', [0.43 0.805 0.07 0.035]);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Load the problem', 'Units', 'normalized', 'Position', [0.02 0.755 0.48 0.04], 'Callback', @on_load_problem);
elements_text = uicontrol(figure_handle, 'Style', 'text', 'String', 'Elements:', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.715 0.48 0.03]);

uicontrol(figure_handle, 'Style', 'text', 'String', 'Defects to include (selected = included)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.68 0.48 0.03]);
defect_list = uicontrol(figure_handle, 'Style', 'listbox', 'String', {}, 'Max', 2, 'Min', 0, 'Units', 'normalized', 'Position', [0.02 0.27 0.48 0.41], 'Callback', @on_defect_selection);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'All', 'Units', 'normalized', 'Position', [0.02 0.225 0.06 0.037], 'Callback', @on_select_all);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'None', 'Units', 'normalized', 'Position', [0.085 0.225 0.06 0.037], 'Callback', @on_select_none);
pattern_edit = uicontrol(figure_handle, 'Style', 'edit', 'String', 'V_', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.15 0.225 0.13 0.037], 'TooltipString', 'regular expression on the defect names');
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Add matching', 'Units', 'normalized', 'Position', [0.285 0.225 0.105 0.037], 'Callback', @on_add_matching);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Remove matching', 'Units', 'normalized', 'Position', [0.395 0.225 0.105 0.037], 'Callback', @on_remove_matching);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Defect groups', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.18 0.14 0.03]);
grouping_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'material default groups', 'no groups', 'from a grouping file...'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.17 0.18 0.33 0.035], 'Callback', @on_grouping);
grouping_text = uicontrol(figure_handle, 'Style', 'text', 'String', '', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.14 0.48 0.035]);

uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Problem to workspace', 'Units', 'normalized', 'Position', [0.02 0.085 0.115 0.045], 'Callback', @on_to_workspace);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Workspace to problem', 'Units', 'normalized', 'Position', [0.141 0.085 0.115 0.045], 'Callback', @on_from_workspace);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Save problem...', 'Units', 'normalized', 'Position', [0.263 0.085 0.115 0.045], 'Callback', @on_save_problem);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Load saved problem...', 'Units', 'normalized', 'Position', [0.385 0.085 0.115 0.045], 'Callback', @on_load_saved_problem);
status_text = uicontrol(figure_handle, 'Style', 'text', 'String', 'Choose a material and press "Load the problem".', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.01 0.96 0.06]);

%% right: the calculations
uicontrol(figure_handle, 'Style', 'text', 'String', 'Calculations', 'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.55 0.94 0.43 0.03]);
calculation_names = {'KROGER.EQ: full equilibrium', 'KROGER.FQ: equilibrium + full quench', 'Constrained equilibrium (KROGER.EQ)', 'Variable sweep (KROGER.EQ, KROGER.FQ)', 'KROGER.SQ: continuous cooling', 'KROGER.DK: defect kinetics', 'D3RP: profiles vs depth', 'Open results...'};
calculation_help = {
    'Every defect, carrier and element equilibrates with the chemical potentials at each temperature.'
    'Equilibrium at each temperature, then defect totals frozen and chargestates/carriers re-equilibrated at the quench T.'
    'Equilibrium with fixed element totals, fixed defect concentrations or a material setting (e.g. stoichiometry).'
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
        set(status_text, 'String', sprintf('%s: press "Load the problem" (the default setup needs the thermochemistry G functions on the path).', material.name));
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
                conditions = evalin('base', 'conditions');
                defects = evalin('base', 'defects');
                set(temperature_edit, 'String', mat2str(conditions.T_equilibrium));
            else
                material = materials(material_index);
                T_list = local_evaluate(get(temperature_edit, 'String'));
                database_list = get(database_menu, 'String');
                database_file = database_list{get(database_menu, 'Value')};
                set(status_text, 'String', sprintf('Setting up %s with %s ...', material.name, database_file));
                drawnow
                [conditions, defects] = feval(material.equilibrium_setup, T_list, database_file);
            end
        catch setup_error
            set(status_text, 'String', ['Could not load the problem: ' setup_error.message]);
            return
        end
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
        set(defect_list, 'String', names, 'ListboxTop', 1);
        selected = find(~ismember(names, previous_excluded));
        set(defect_list, 'Value', selected);
        set(elements_text, 'String', ['Elements: ' strjoin(cellstr(defects.element_names), ', ')]);
        on_grouping();
        set(status_text, 'String', sprintf('Loaded: %d defects (%d chargestates), %d elements, %d temperatures.', defects.num_defects, defects.num_cs, defects.num_elements, numel(conditions.T_equilibrium)));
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
        grouping = [];
        if isempty(defects)
            return
        end
        choice = get(grouping_menu, 'Value');
        material_index = get(material_menu, 'Value');
        if choice == 1 && material_index <= numel(materials) && ~isempty(materials(material_index).group_names)
            grouping = defect_groups_from_patterns(defects, materials(material_index).group_names, materials(material_index).group_patterns);
        elseif choice == 3
            [file_name, path_name] = uigetfile('*.mat', 'KROGER grouping file (group_together_columns, group_names)');
            if isequal(file_name, 0)
                set(grouping_menu, 'Value', 2);
            else
                grouping = load(fullfile(path_name, file_name));
                if max(grouping.group_together_columns(:)) > defects.num_defects
                    errordlg('This grouping file refers to defects that are not in the database.', 'KROGER');
                    grouping = [];
                    set(grouping_menu, 'Value', 2);
                end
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
        run_conditions.T_fullquench = local_evaluate(get(quench_edit, 'String'));
        run_conditions.kBT_fullquench = run_conditions.kB*run_conditions.T_fullquench;
        run_conditions.Nd = local_evaluate(get(donor_edit, 'String'));
        run_conditions.Na = local_evaluate(get(acceptor_edit, 'String'));
        excluded = local_excluded_names();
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
        if calculation_index == 8
            KROGER_gui_open_results();
            return
        end
        needsProblem = calculation_index <= 4;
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
            KROGER_gui_equilibrium(run_conditions, defects, settings, 'constrained');
        elseif calculation_index == 4
            KROGER_gui_sweep(run_conditions, defects, settings);
        elseif calculation_index == 5
            KROGER_gui_DK(settings, 'SQ');
        elseif calculation_index == 6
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
        assignin('base', 'conditions', loaded.conditions_saved);
        assignin('base', 'defects', loaded.defects);
        on_from_workspace();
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


function value = local_evaluate(text)
% a number or a MATLAB expression such as 2100:-200:500 or logspace(-8, 0, 5)
value = str2num(text); %#ok<ST2NM>
if isempty(value)
    error('Cannot read "%s" as a number or vector.', text)
end
end
