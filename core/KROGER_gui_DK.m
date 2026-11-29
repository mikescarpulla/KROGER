function figure_handle = KROGER_gui_DK(settings, mode, results_file)
% Window for the 0D kinetic calculations of KROGER.DK and their analysis,
% launched from KROGER_gui:
%   KROGER_gui_DK(settings, 'SQ')               KROGER.SQ: continuous cooling
%                                               from equilibrium (sequential quenching)
%   KROGER_gui_DK(settings, 'DK')               KROGER.DK: defect kinetics with
%                                               generation sources (radiation damage,
%                                               ion implantation, e-h pairs) and
%                                               illumination (dbt optics package)
%   KROGER_gui_DK([], mode, results_file)       analyze a saved run
% The problem (defect and reaction databases, precipitate definitions) is
% the kinetic setup of the material (KROGER_materials: kinetic_setup).
% Left: the temperature history T(t), the ambient, the elements that
% cannot leave, the sinks (slab thickness, other sinks), precipitates with
% optional seeds, and the defects to simulate.  DK adds (middle): the
% initial state ('equilibrium' at T(1), or 'fullquench': equilibrium at T
% init, frozen and re-equilibrated at T(1)), the generation sources (a
% table: name, species separated by ' + ', coefficients, rate, on and off
% times) and the light (the dbt params function of the material, e.g.
% CdTe_dbt_params, band-to-band generation, trap photoionization
% transitions, on and off times).  Right: the results vs temperature or
% time - defect families, chargestates, Fermi level, element totals (each
% selected item is its own curve, optionally with the equilibrium with the
% ambient at each T: the state the crystal reaches when its defects can
% exchange atoms with the ambient, the closed elements kept at their
% totals; a thick slab with immobile or trapped defects cannot reach it), the
% precipitate number density (cm^-3), mean radius and atoms held, the
% precipitate size distribution (histogram) at any output time, and the
% generation rates and light intensity.  Every plotted data set can be
% saved as .mat or text (KROGER_loop_export).
if nargin < 1
    settings = [];
end
if nargin < 2 || isempty(mode)
    mode = 'SQ';
end
if nargin < 3
    results_file = '';
end
isDK = strcmp(mode, 'DK');
sol = [];
extracted = [];
kinetic_conditions = [];
kinetic_defects = [];
rxns = [];
precips = [];
quantity_names = {'Defect families', 'Chargestates and carriers', 'Fermi level', 'Element totals in defects', 'Precipitate number density', 'Precipitate mean radius', 'Atoms (units) in precipitates', 'Precipitate size distribution', 'Generation rates', 'Light intensity'};
dbt_params = [];
window_name = 'KROGER.SQ: continuous cooling';
analysis_left = 0.235;
if isDK
    window_name = 'KROGER.DK: defect kinetics';
    analysis_left = 0.435;
end

figure_handle = figure('Name', window_name, 'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'figure', 'Units', 'normalized', 'Position', [0.05 0.07 0.9 0.85]);

%% left: the calculation
input_panel = uipanel('Parent', figure_handle, 'Title', window_name, 'Units', 'normalized', 'Position', [0.005 0.01 0.225 0.98]);
problem_text = uicontrol(input_panel, 'Style', 'text', 'String', 'No kinetic problem loaded (analysis only).', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.94 0.96 0.05]);
time_edit = local_row(input_panel, 0.895, 'times (s)', '[0 873]');
temperature_edit = local_row(input_panel, 0.85, 'temperatures (K)', '[1173 300]');
ramp_help = 'T start and T end (K) and the cooling rate (K/s); Fill writes the times and temperatures above';
uicontrol(input_panel, 'Style', 'text', 'String', 'ramp', 'TooltipString', ramp_help, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.805 0.14 0.035]);
start_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '1173', 'TooltipString', 'T start (K)', 'Units', 'normalized', 'Position', [0.17 0.805 0.24 0.04]);
end_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '300', 'TooltipString', 'T end (K)', 'Units', 'normalized', 'Position', [0.42 0.805 0.17 0.04]);
rate_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '1', 'TooltipString', 'cooling rate (K/s)', 'Units', 'normalized', 'Position', [0.60 0.805 0.18 0.04]);
uicontrol(input_panel, 'Style', 'pushbutton', 'String', 'Fill', 'TooltipString', ramp_help, 'Units', 'normalized', 'Position', [0.79 0.805 0.19 0.04], 'Callback', @on_fill);
output_edit = local_row(input_panel, 0.76, 'output points', '101');
ambient_label = uicontrol(input_panel, 'Style', 'text', 'String', 'ambient', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.715 0.54 0.035]);
ambient_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '', 'Units', 'normalized', 'Position', [0.57 0.715 0.41 0.04]);
closed_names_edit = local_row(input_panel, 0.67, 'closed elements', '', 'Elements that cannot leave the crystal (their totals stay fixed), separated by spaces');
closed_totals_edit = local_row(input_panel, 0.625, 'their totals (cm^-3)', '', 'One total for each closed element');
slab_edit = local_row(input_panel, 0.58, 'slab thickness (cm)', '0.1', 'Both faces are sinks; Inf = no surfaces');
k2_edit = local_row(input_panel, 0.535, 'other sinks k2 (cm^-2)', '0', 'Sink strength of dislocations and other sinks (cm^-2)');
precips_box = uicontrol(input_panel, 'Style', 'checkbox', 'String', 'precipitates', 'Value', 0, 'Enable', 'off', 'Units', 'normalized', 'Position', [0.02 0.49 0.96 0.04]);
seed_density_edit = local_row(input_panel, 0.445, 'seeds (cm^-3)', '0', 'Seed precipitates present at the start (cm^-3)');
seed_size_edit = local_row(input_panel, 0.40, 'seed size (units)', '1000');
grid_edit = local_row(input_panel, 0.355, 'size grid', '', 'Precipitate size grid: explicit sizes, max size, bin ratio');
uicontrol(input_panel, 'Style', 'text', 'String', 'Defects to simulate (selected)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.315 0.96 0.035]);
defect_list = uicontrol(input_panel, 'Style', 'listbox', 'String', {}, 'Max', 2, 'Min', 0, 'Units', 'normalized', 'Position', [0.02 0.14 0.96 0.175]);
file_edit = local_row(input_panel, 0.09, 'results file', KROGER_results_file('default', ['KROGER_' mode '_results.mat']));
uicontrol(input_panel, 'Style', 'pushbutton', 'String', ['Run ' window_name], 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.02 0.035 0.96 0.045], 'Callback', @on_run);
status_text = uicontrol(input_panel, 'Style', 'text', 'String', '', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.0 0.96 0.035]);

%% middle (DK): initial state, generation sources and light
sources_panel = uipanel('Parent', figure_handle, 'Title', 'Initial state, generation and light', 'Units', 'normalized', 'Position', [0.232 0.01 0.20 0.98], 'Visible', 'off');
uicontrol(sources_panel, 'Style', 'text', 'String', 'initial state', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.945 0.54 0.035]);
init_menu = uicontrol(sources_panel, 'Style', 'popupmenu', 'String', {'equilibrium', 'fullquench'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.57 0.945 0.41 0.04]);
init_T_edit = local_row(sources_panel, 0.90, 'T init (K)', '1173', 'Equilibrium temperature of the fullquench initial state (K)');
uicontrol(sources_panel, 'Style', 'text', 'String', 'output times', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.855 0.54 0.035]);
spacing_menu = uicontrol(sources_panel, 'Style', 'popupmenu', 'String', {'log-spaced', 'linear'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.57 0.855 0.41 0.04]);
uicontrol(sources_panel, 'Style', 'text', 'String', 'Generation sources', 'TooltipString', 'One source per row: a name, its species separated by '' + '' (with spaces), their coefficients, the rate (cm^-3 s^-1) and the on and off times (s)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.81 0.96 0.035]);
source_data = repmat({'', '', '', 0, 0, 0}, 4, 1);
source_table = uitable(sources_panel, 'Data', source_data, 'ColumnName', {'name', 'species', 'coefficients', 'rate', 'on (s)', 'off (s)'}, 'ColumnEditable', true(1, 6), 'ColumnFormat', {'char', 'char', 'char', 'numeric', 'numeric', 'numeric'}, 'RowName', [], 'Units', 'normalized', 'Position', [0.02 0.58 0.96 0.23]);
uicontrol(sources_panel, 'Style', 'text', 'String', 'Light (dbt optics package on the path)', 'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.535 0.96 0.035]);
dbt_edit = local_row(sources_panel, 0.49, 'dbt params function', '');
band_to_band_box = uicontrol(sources_panel, 'Style', 'checkbox', 'String', 'band-to-band generation', 'Value', 0, 'Units', 'normalized', 'Position', [0.02 0.445 0.96 0.04]);
light_time_edit = local_row(sources_panel, 0.40, 'light on, off (s)', '');
uicontrol(sources_panel, 'Style', 'text', 'String', 'Trap photoionization', 'TooltipString', 'One transition per row: the occupied chargestate (with the extra electron) and the empty one', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.355 0.96 0.035]);
transition_data = repmat({'', ''}, 4, 1);
transition_table = uitable(sources_panel, 'Data', transition_data, 'ColumnName', {'occupied', 'empty'}, 'ColumnEditable', [true true], 'ColumnFormat', {'char', 'char'}, 'RowName', [], 'Units', 'normalized', 'Position', [0.02 0.12 0.96 0.235]);
uicontrol(sources_panel, 'Style', 'text', 'String', 'Species names: see "Chargestates and carriers" after a run (e^{-}, h^{+}, V_{Cd}^{-2}, ...).', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.02 0.96 0.09]);
if isDK
    set(sources_panel, 'Visible', 'on');
end

%% right: the analysis
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Load results...', 'Units', 'normalized', 'Position', [analysis_left 0.945 0.070 0.04], 'Callback', @on_load);
results_text = uicontrol(figure_handle, 'Style', 'text', 'String', 'no results', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [analysis_left + 0.074 0.945 0.429 0.035]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Quantity', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [analysis_left 0.90 0.047 0.03]);
quantity_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', quantity_names, 'Value', 1, 'Units', 'normalized', 'Position', [analysis_left + 0.047 0.90 0.133 0.035], 'Callback', @on_quantity);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Items (one curve each)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [analysis_left 0.86 0.179 0.03]);
item_list = uicontrol(figure_handle, 'Style', 'listbox', 'String', {}, 'Max', 2, 'Min', 0, 'Units', 'normalized', 'Position', [analysis_left 0.42 0.179 0.44]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'x axis', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [analysis_left 0.375 0.047 0.03]);
x_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'temperature (K)', 'time (s)'}, 'Value', 1, 'Units', 'normalized', 'Position', [analysis_left + 0.047 0.375 0.133 0.035]);
equilibrium_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', 'with the ambient equilibrium at each T', 'TooltipString', 'Equilibrium with the ambient (closed elements at their totals), which a thick slab with immobile or trapped defects cannot reach', 'Value', 0, 'Units', 'normalized', 'Position', [analysis_left 0.335 0.179 0.035]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Size distribution at', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [analysis_left 0.29 0.179 0.03]);
time_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'-'}, 'Value', 1, 'Units', 'normalized', 'Position', [analysis_left 0.255 0.179 0.035]);
histogram_x_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'vs radius (nm)', 'vs size (units)'}, 'Value', 1, 'Units', 'normalized', 'Position', [analysis_left 0.215 0.179 0.035]);
histogram_y_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'number per size cell (cm^-3)', 'number per unit size (cm^-3)', 'number per nm of radius (cm^-3 nm^-1)'}, 'Value', 1, 'Units', 'normalized', 'Position', [analysis_left 0.175 0.179 0.035]);
log_x_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', 'log x', 'Value', 0, 'Units', 'normalized', 'Position', [analysis_left 0.135 0.055 0.03]);
log_y_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', 'log y', 'Value', 1, 'Units', 'normalized', 'Position', [analysis_left + 0.059 0.135 0.055 0.03]);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Plot', 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [analysis_left 0.085 0.179 0.045], 'Callback', @on_plot);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Save .mat...', 'Units', 'normalized', 'Position', [analysis_left 0.035 0.058 0.045], 'Callback', {@on_save, '*.mat'});
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Save text...', 'Units', 'normalized', 'Position', [analysis_left + 0.061 0.035 0.058 0.045], 'Callback', {@on_save, '*.txt'});
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'To workspace', 'Units', 'normalized', 'Position', [analysis_left + 0.122 0.035 0.058 0.045], 'Callback', @on_to_workspace);
plot_axes = axes('Parent', figure_handle, 'Units', 'normalized', 'Position', [analysis_left + 0.235 0.08 0.75 - analysis_left 0.82]);
if isDK
    set(x_menu, 'Value', 2);
    set(log_x_box, 'Value', 1);
end

if ~isempty(settings)
    load_kinetic_problem();
end
if ~isempty(results_file)
    load_results(results_file);
end


    %% the calculation
    function load_kinetic_problem()
        material = settings.material;
        set(problem_text, 'String', sprintf('Setting up the kinetic problem of %s (%s)...', material.name, material.kinetic_setup));
        drawnow
        try
            [kinetic_conditions, kinetic_defects, rxns, precips] = local_kinetic_setup(material);
        catch setup_error
            set(problem_text, 'String', ['Could not set up the kinetic problem: ' setup_error.message]);
            return
        end
        names = cellstr(kinetic_defects.defect_names);
        isLeftOut = KROGER_kinetic_defects_left_out(kinetic_defects, settings.excluded_defect_names);
        set(defect_list, 'String', names, 'Value', find(~isLeftOut));
        set(problem_text, 'String', sprintf('%s: %d defects (%d left out in the main window), %d reactions, %d precipitate types', material.name, numel(names), sum(isLeftOut), local_count_reactions(rxns), numel(precips)), 'TooltipString', sprintf('kinetic setup: %s', material.kinetic_setup));
        set(ambient_label, 'String', material.ambient_description);
        set(ambient_edit, 'String', material.default_ambient);
        closed_names = material.closed_element_names;
        closed_totals = material.closed_element_totals;
        if isfield(kinetic_conditions, 'fixed_element_names')
            closed_names = kinetic_conditions.fixed_element_names;
            closed_totals = kinetic_conditions.fixed_element_concs;
        end
        set(closed_names_edit, 'String', strjoin(closed_names, ' '));
        set(closed_totals_edit, 'String', num2str(closed_totals));
        if isfield(kinetic_conditions, 'T_anneal')
            set(start_edit, 'String', num2str(kinetic_conditions.T_anneal));
            on_fill();
        end
        if ~isempty(precips)
            set(precips_box, 'Enable', 'on', 'Value', 1);
            set(grid_edit, 'String', sprintf('%g %g %g', precips(1).N_explicit, precips(1).N_max, precips(1).bin_ratio));
        end
        if isfield(material, 'dbt_params')
            set(dbt_edit, 'String', material.dbt_params);
        end
        if isDK
            % an isothermal hour at the start temperature
            set(time_edit, 'String', '[0 3600]');
            set(temperature_edit, 'String', mat2str(local_vector(start_edit, 'T start (K)')*[1 1], 6));
        end
    end


    function on_fill(~, ~)
        % times and temperatures of a ramp from T start to T end at the rate
        try
            T_start = local_number(start_edit, 'T start (K)');
            T_end = local_number(end_edit, 'T end (K)');
            rate = local_number(rate_edit, 'Rate (K/s)');
            if rate <= 0
                error('Rate (K/s): give a rate above zero.')
            end
        catch input_error
            errordlg(input_error.message, 'KROGER');
            return
        end
        duration = abs(T_start - T_end)/rate;
        set(time_edit, 'String', mat2str([0 duration], 6));
        set(temperature_edit, 'String', mat2str([T_start T_end], 6));
    end


    function on_run(~, ~)
        if isempty(kinetic_defects)
            errordlg('No kinetic problem: open this window from the KROGER main window with a material.', 'KROGER');
            return
        end
        run_precips = [];
        try
            run_conditions = local_run_conditions();
            run_dbt_params = local_dbt_params(run_conditions);
            if get(precips_box, 'Value') == 1
                run_precips = local_size_grid(precips, local_vector(grid_edit, 'Size grid', 'any'));
                seed_density = local_number(seed_density_edit, 'Seed precipitates (cm^-3)');
                if seed_density > 0
                    seed_cells = local_seed_cells(run_conditions, run_precips, seed_density, local_number(seed_size_edit, 'Seed size (units)'));
                    if isDK
                        run_conditions.DK_init_precips = seed_cells;
                    else
                        run_conditions.SQ_init_precips = seed_cells;
                    end
                end
            end
            file_name = get(file_edit, 'String');
            KROGER_results_file('check', file_name);
        catch input_error
            errordlg(input_error.message, 'KROGER');
            return
        end
        set(status_text, 'String', 'Running (this can take minutes)...');
        drawnow
        try
            if isDK
                run_sol = KROGER.DK(run_conditions, kinetic_defects, rxns, run_precips, run_dbt_params);
            else
                run_sol = KROGER.SQ(run_conditions, kinetic_defects, rxns, run_precips);
            end
        catch run_error
            set(status_text, 'String', ['The run failed: ' run_error.message]);
            return
        end
        saved.sol = run_sol;
        saved.conditions = run_conditions;
        saved.defects = kinetic_defects;
        saved.rxns = rxns;
        saved.precips = run_precips;
        saved.dbt_params = run_dbt_params;
        try
            save(file_name, '-struct', 'saved', '-v7');
        catch save_error
            % the run is kept in the window even when it cannot be saved
            show_results(run_sol, 'this run (not saved)');
            set(status_text, 'String', sprintf('Done: %d steps, but not saved: %s', run_sol.nsteps, save_error.message));
            return
        end
        set(status_text, 'String', sprintf('Done: %d steps. Saved to %s', run_sol.nsteps, file_name));
        load_results(file_name);
    end


    function run_conditions = local_run_conditions()
        run_conditions = kinetic_conditions;
        material = settings.material;
        if ~isempty(material.ambient_mu_function)
            run_conditions.ambient_mu_function = material.ambient_mu_function;
        end
        times = local_vector(time_edit, 'Times (s)', 'any');
        temperatures = local_vector(temperature_edit, 'Temperatures (K)', 'any');
        if numel(times) ~= numel(temperatures) || numel(times) < 2
            error('Give the same number (at least 2) of times and temperatures.')
        end
        num_outputs = round(local_number(output_edit, 'Output points'));
        output_times = linspace(times(1), times(end), num_outputs);
        isLog = isDK && get(spacing_menu, 'Value') == 1;
        if isLog
            duration = times(end) - times(1);
            output_times = times(1) + [0 logspace(log10(duration) - 9, log10(duration), num_outputs - 1)];
        end
        run_conditions.fixed_element_names = strsplit(strtrim(get(closed_names_edit, 'String')));
        run_conditions.fixed_element_concs = local_vector(closed_totals_edit, 'Totals of the elements that cannot leave (cm^-3)');
        if isempty(strtrim(get(closed_names_edit, 'String')))
            run_conditions.fixed_element_names = {};
            run_conditions.fixed_element_concs = [];
        end
        if numel(run_conditions.fixed_element_names) ~= numel(run_conditions.fixed_element_concs)
            error('Give one total for each element that cannot leave.')
        end
        names = get(defect_list, 'String');
        selected = get(defect_list, 'Value');
        run_conditions.kinetic_defect_list = {};
        if numel(selected) < numel(names)
            run_conditions.kinetic_defect_list = names(selected);
        end
        ambient = local_vector(ambient_edit, 'Ambient');
        if ~isDK
            run_conditions.SQ_time = times(:)';
            run_conditions.SQ_T = temperatures(:)';
            run_conditions.SQ_t_out = output_times;
            run_conditions.SQ_ambient = ambient;
            run_conditions.SQ_slab_thickness = local_number(slab_edit, 'Slab thickness (cm)');
            run_conditions.SQ_k2_extra = local_number(k2_edit, 'Other sink strength k2 (cm^-2)');
            run_conditions.DK_verbose = 0;
            return
        end
        run_conditions.DK_time = times(:)';
        run_conditions.DK_T = temperatures(:)';
        run_conditions.DK_t_out = output_times;
        init_modes = get(init_menu, 'String');
        run_conditions.DK_init = init_modes{get(init_menu, 'Value')};
        run_conditions.DK_init_T = local_number(init_T_edit, 'T init for fullquench (K)');
        T_range = [temperatures(:); run_conditions.DK_init_T];
        run_conditions.DK_mu_T = linspace(min(T_range), max(T_range), 46)';
        run_conditions.DK_mu = ambient_mu_table(run_conditions.DK_mu_T, ambient, run_conditions, kinetic_defects);
        run_conditions.DK_slab_thickness = local_number(slab_edit, 'Slab thickness (cm)');
        run_conditions.DK_k2_extra = local_number(k2_edit, 'Other sink strength k2 (cm^-2)');
        run_conditions.DK_verbose = 0;
        run_conditions.DK_generation = local_generation(get(source_table, 'Data'));
        transitions = local_transitions(get(transition_table, 'Data'));
        run_conditions.DK_optical_transitions = transitions;
        run_conditions.DK_band_to_band = 'Off';
        if get(band_to_band_box, 'Value') == 1
            run_conditions.DK_band_to_band = 'On';
        end
        light_times = local_vector(light_time_edit, 'Light on, off (s)');
        if numel(light_times) == 2
            run_conditions.DK_light_time = light_times(:)';
            run_conditions.DK_light_intensity = [1 1];
        elseif ~isempty(light_times)
            error('Give the light on and off times as two numbers (or leave it empty: always on).')
        end
    end


    function run_dbt_params = local_dbt_params(run_conditions)
        % the dbt params of the light, when the run has light
        run_dbt_params = [];
        hasLight = isDK && (~isempty(run_conditions.DK_optical_transitions) || strcmp(run_conditions.DK_band_to_band, 'On'));
        if ~hasLight
            return
        end
        function_name = strtrim(get(dbt_edit, 'String'));
        if isempty(function_name)
            error('The light needs a dbt params function (e.g. CdTe_dbt_params).')
        end
        if exist('dbt_rates', 'file') ~= 2
            error('The light needs the dbt optics package (dbt_*.m) on the path.')
        end
        run_dbt_params = feval(function_name);
    end


    function seed = local_seed_cells(run_conditions, run_precips, seed_density, seed_size)
        temperatures = local_vector(temperature_edit, 'Temperatures (K)', 'any');
        model = kinetic_network(kinetic_defects, run_conditions, temperatures(1), rxns);
        cells = precips_setup(run_precips, model, kinetic_defects);
        seed = zeros(sum([cells.nz]), 1);
        seed_cell = find(cells(1).cell_a <= seed_size & cells(1).cell_b >= seed_size, 1);
        if isempty(seed_cell)
            error('The seed size is outside the size grid of %s.', cells(1).name)
        end
        seed(cells(1).off + seed_cell) = seed_density;
    end


    %% the analysis
    function on_load(~, ~)
        [file_name, path_name] = uigetfile('*.mat', 'Continuous cooling results');
        if isequal(file_name, 0)
            return
        end
        load_results(fullfile(path_name, file_name));
    end


    function load_results(file_name)
        loaded = load(file_name);
        if ~isfield(loaded, 'sol') || ~isfield(loaded.sol, 'Cfam')
            errordlg('This file has no KROGER.DK or KROGER.SQ result (variable sol).', 'KROGER');
            return
        end
        isAnalysisOnly = isempty(kinetic_defects);
        if isAnalysisOnly && isfield(loaded, 'conditions')
            show_run_inputs(loaded);
        end
        show_results(loaded.sol, file_name);
    end


    function show_run_inputs(loaded)
        % the inputs of a loaded run, for reference (running needs the
        % window opened from the KROGER main window)
        run_conditions = loaded.conditions;
        prefix = 'SQ_';
        if isDK
            prefix = 'DK_';
        end
        local_show(time_edit, run_conditions, [prefix 'time']);
        local_show(temperature_edit, run_conditions, [prefix 'T']);
        isRamp = isfield(run_conditions, [prefix 'time']) && numel(run_conditions.([prefix 'time'])) == 2;
        if isRamp
            times = run_conditions.([prefix 'time']);
            temperatures = run_conditions.([prefix 'T']);
            set(start_edit, 'String', sprintf('%.6g', temperatures(1)));
            set(end_edit, 'String', sprintf('%.6g', temperatures(end)));
            set(rate_edit, 'String', sprintf('%.4g', abs(temperatures(end) - temperatures(1))/(times(end) - times(1))));
        end
        if isfield(run_conditions, [prefix 't_out'])
            set(output_edit, 'String', num2str(numel(run_conditions.([prefix 't_out']))));
        end
        local_show(ambient_edit, run_conditions, 'SQ_ambient');
        local_show(slab_edit, run_conditions, [prefix 'slab_thickness']);
        local_show(k2_edit, run_conditions, [prefix 'k2_extra']);
        if isfield(run_conditions, 'fixed_element_names')
            set(closed_names_edit, 'String', strjoin(cellstr(run_conditions.fixed_element_names), ' '));
            set(closed_totals_edit, 'String', num2str(run_conditions.fixed_element_concs));
        end
        local_show(init_T_edit, run_conditions, 'DK_init_T');
        if isfield(run_conditions, 'DK_init')
            init_choice = find(strcmp(get(init_menu, 'String'), run_conditions.DK_init), 1);
            if ~isempty(init_choice)
                set(init_menu, 'Value', init_choice);
            end
        end
        if isfield(loaded, 'defects')
            names = cellstr(loaded.defects.defect_names);
            selected = 1:numel(names);
            if isfield(run_conditions, 'kinetic_defect_list') && ~isempty(run_conditions.kinetic_defect_list)
                selected = find(ismember(names, run_conditions.kinetic_defect_list));
            end
            set(defect_list, 'String', names, 'Value', selected);
        end
        set(problem_text, 'String', 'Inputs of the loaded run (to run, open this window from the KROGER main window).');
    end


    function show_results(new_sol, source)
        % the new results, plotted at once with the same quantity and items
        previous_items = get(item_list, 'String');
        previous_selected = {};
        if ~isempty(previous_items)
            previous_items = cellstr(previous_items);
            previous_selected = previous_items(get(item_list, 'Value'));
        end
        sol = new_sol;
        set(results_text, 'String', sprintf('%s: %g to %g K in %g s, %d outputs', source, sol.T(1), sol.T(end), sol.t(end) - sol.t(1), numel(sol.t)));
        time_labels = cell(1, numel(sol.t));
        for output_index = 1:numel(sol.t)
            time_labels{output_index} = sprintf('%d: t = %.4g s, T = %.1f K', output_index, sol.t(output_index), sol.T(output_index));
        end
        set(time_menu, 'String', time_labels, 'Value', numel(sol.t));
        on_quantity();
        kept = find(ismember(get(item_list, 'String'), previous_selected));
        if ~isempty(kept)
            set(item_list, 'Value', kept);
        end
        on_plot([], [], true);
    end


    function on_quantity(~, ~)
        if isempty(sol)
            return
        end
        quantity = get(quantity_menu, 'Value');
        items = local_items(sol, quantity);
        first_item = [];
        if ~isempty(items)
            first_item = 1;
        end
        set(item_list, 'String', items, 'Value', first_item, 'ListboxTop', 1);
        if quantity == 1
            % the families present in the crystal
            biggest = max(sol.Cfam, [], 2);
            set(item_list, 'Value', find(biggest >= 1e-3*max(biggest)));
        end
    end


    function on_plot(~, ~, isQuiet)
        % isQuiet (redrawing after a run or a load): nothing to plot clears
        % the axes instead of showing a dialog
        if nargin < 3
            isQuiet = false;
        end
        if isempty(sol)
            errordlg('Run or load a calculation first.', 'KROGER');
            return
        end
        quantity = get(quantity_menu, 'Value');
        selected = get(item_list, 'Value');
        if isempty(selected)
            local_clear_plot(isQuiet, 'Choose at least one item.');
            return
        end
        try
            if quantity == 8
                extracted = local_histogram(sol, selected(1), get(time_menu, 'Value'), get(histogram_x_menu, 'Value'), get(histogram_y_menu, 'Value'));
            else
                extracted = local_curves(sol, quantity, selected, get(x_menu, 'Value'), get(equilibrium_box, 'Value') == 1);
            end
        catch plot_error
            local_clear_plot(isQuiet, plot_error.message);
            return
        end
        scales.log_x = get(log_x_box, 'Value') == 1;
        scales.log_y = false;
        scales.log_data = get(log_y_box, 'Value') == 1 && quantity ~= 3;
        % cooling runs from left to right on a temperature axis
        scales.reverse_x = quantity < 8 && get(x_menu, 'Value') == 1;
        KROGER_plot_extracted(plot_axes, extracted, scales);
    end


    function local_clear_plot(isQuiet, message)
        if isQuiet
            cla(plot_axes, 'reset');
            extracted = [];
        else
            errordlg(message, 'KROGER');
        end
    end


    function on_save(~, ~, pattern)
        if isempty(extracted)
            errordlg('Plot a data set first.', 'KROGER');
            return
        end
        [file_name, path_name] = uiputfile(pattern, 'Save the plotted data');
        if isequal(file_name, 0)
            return
        end
        KROGER_loop_export(extracted, fullfile(path_name, file_name));
    end


    function on_to_workspace(~, ~)
        if isempty(extracted)
            errordlg('Plot a data set first.', 'KROGER');
            return
        end
        assignin('base', 'extracted', extracted);
        assignin('base', 'DK_sol', sol);
        fprintf('%s: the plotted data are in "extracted", the full result in "DK_sol"\n', window_name);
    end

end


function items = local_items(sol, quantity)
hasPrecips = isfield(sol, 'precips_names');
if quantity == 1
    items = sol.fam_names(:);
elseif quantity == 2
    items = sol.names(:);
elseif quantity == 3
    items = {'EF'};
elseif quantity == 4
    names = cellstr(sol.element_names);
    items = names(local_element_rows(sol));
    items = items(:);
elseif quantity == 9
    items = {};
    if isfield(sol, 'generation_names')
        items = sol.generation_names(:);
    end
elseif quantity == 10
    items = {'light intensity'};
elseif hasPrecips
    items = sol.precips_names(:);
else
    items = {};
end
end


function local_show(edit_handle, conditions, field)
% a field of a loaded run in its input box (left as it is when absent)
if ~isfield(conditions, field)
    return
end
value = conditions.(field);
if isscalar(value)
    set(edit_handle, 'String', sprintf('%.6g', value));
else
    set(edit_handle, 'String', mat2str(value(:)', 6));
end
end


function rows = local_element_rows(sol)
% the elements that occur in the simulated defects (the defect database can
% list more elements than the kinetic problem uses)
rows = find(any(sol.element_totals_defects ~= 0, 2));
end


function extracted = local_curves(sol, quantity, selected, x_choice, withEquilibrium)
% the selected items of one quantity vs temperature or time, one curve each
items = local_items(sol, quantity);
isPrecipitates = quantity >= 5 && quantity <= 8;
if isPrecipitates && ~isfield(sol, 'precips_names')
    error('This run has no precipitates.')
end
units = 'cm^-3';
if quantity == 1
    data = sol.Cfam(selected, :)';
    label = 'defect families';
elseif quantity == 2
    data = sol.c(selected, :)';
    label = 'chargestates and carriers';
elseif quantity == 3
    data = sol.EF(:);
    label = 'Fermi level';
    units = 'eV';
elseif quantity == 4
    rows = local_element_rows(sol);
    data = sol.element_totals_defects(rows(selected), :)';
    label = 'element totals in defects';
elseif quantity == 5
    data = sol.precips_number(selected, :)';
    label = 'precipitate number density';
elseif quantity == 6
    data = sol.precips_mean_radius_nm(selected, :)';
    label = 'precipitate mean radius';
    units = 'nm';
elseif quantity == 9
    data = sol.generation_rates(selected, :)';
    label = 'generation rates';
    units = 'cm^-3 s^-1';
elseif quantity == 10
    data = sol.light_intensity(:);
    label = 'light intensity';
    units = 'relative';
else
    data = sol.precips_units(selected, :)';
    label = 'atoms (units) in precipitates';
end
names = items(selected);
names = names(:)';
hasEquilibrium = withEquilibrium && isfield(sol, 'c_equilibrium') && quantity <= 3;
if hasEquilibrium
    if quantity == 1
        equilibrium = zeros(numel(sol.t), numel(selected));
        for item_index = 1:numel(selected)
            equilibrium(:, item_index) = sum(sol.c_equilibrium(sol.fam_members{selected(item_index)}, :), 1)';
        end
    elseif quantity == 2
        equilibrium = sol.c_equilibrium(selected, :)';
    else
        equilibrium = sol.EF_equilibrium(:);
    end
    data = [data equilibrium];
    names = [names strcat(names, ' (ambient equilibrium)')];
end
extracted.data = data;
if x_choice == 1
    extracted.axis_names = {'T'};
    extracted.axis_units = {'K'};
    extracted.axis_values = {sol.T(:)};
else
    extracted.axis_names = {'t'};
    extracted.axis_units = {'s'};
    extracted.axis_values = {sol.t(:)};
end
extracted.fixed_names = {};
extracted.fixed_values = {};
extracted.items = names;
extracted.separate_items = true;
extracted.label = label;
extracted.units = units;
end


function extracted = local_histogram(sol, type_index, output_index, x_choice, y_choice)
% size distribution of one precipitate type at one output time
if ~isfield(sol, 'precips_size_grid')
    error('This run has no precipitate size distribution (no precipitates, or a run from before precips_size_grid).')
end
distribution = precips_size_distribution(sol.precips_size_grid, sol.z(:, output_index), type_index);
if x_choice == 1
    extracted.axis_names = {'radius'};
    extracted.axis_units = {'nm'};
    extracted.axis_values = {distribution.radius_center_nm};
    extracted.bin_lower = distribution.radius_lower_nm;
    extracted.bin_upper = distribution.radius_upper_nm;
else
    extracted.axis_names = {'size'};
    extracted.axis_units = {'units'};
    extracted.axis_values = {distribution.size_center};
    extracted.bin_lower = distribution.size_lower - 0.5;
    extracted.bin_upper = distribution.size_upper + 0.5;
end
if y_choice == 1
    extracted.data = distribution.number_per_cell;
    extracted.units = 'cm^-3 per size cell';
elseif y_choice == 2
    extracted.data = distribution.number_per_unit_size;
    extracted.units = 'cm^-3 per unit of size';
else
    extracted.data = distribution.number_per_nm;
    extracted.units = 'cm^-3 nm^-1';
end
extracted.fixed_names = {'t', 'T', 'total', 'mean radius (nm)'};
extracted.fixed_values = {sol.t(output_index), sol.T(output_index), distribution.number_total, distribution.mean_radius_nm};
extracted.items = {distribution.name};
extracted.separate_items = false;
extracted.label = sprintf('size distribution of %s', distribution.name);
end


function [conditions, defects, rxns, precips] = local_kinetic_setup(material)
% the kinetic problem of a material; setups without precipitates return three outputs
precips = [];
if nargout(material.kinetic_setup) >= 4
    [conditions, defects, rxns, precips] = feval(material.kinetic_setup);
else
    [conditions, defects, rxns] = feval(material.kinetic_setup);
end
end


function count = local_count_reactions(rxns)
count = NaN;
if isfield(rxns, 'num_rxns')
    count = rxns.num_rxns;
elseif isfield(rxns, 'type')
    count = numel(rxns.type);
end
end


function edit_handle = local_row(parent, bottom, label, value, help_text)
% a short label (the details in help_text, shown as the tooltip) and its field
if nargin < 5
    help_text = '';
end
uicontrol(parent, 'Style', 'text', 'String', label, 'TooltipString', help_text, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 bottom 0.54 0.035]);
edit_handle = uicontrol(parent, 'Style', 'edit', 'String', value, 'TooltipString', help_text, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.57 bottom 0.41 0.04]);
end


function value = local_vector(edit_handle, label, count)
% the numbers of a field (KROGER_gui_values); count 'optional' (default:
% an empty field gives []) or 'any' (at least one number)
if nargin < 3
    count = 'optional';
end
value = KROGER_gui_values(get(edit_handle, 'String'), label, count);
end


function value = local_number(edit_handle, label)
value = KROGER_gui_values(get(edit_handle, 'String'), label, 'one');
end


function precips = local_size_grid(precips, grid_values)
% size grid of the first precipitate type: [explicit sizes, max size, bin ratio]
if numel(grid_values) ~= 3
    error('Give the size grid as three numbers: explicit sizes, max size, bin ratio.')
end
precips(1).N_explicit = round(grid_values(1));
precips(1).N_max = grid_values(2);
precips(1).bin_ratio = grid_values(3);
end


function generation = local_generation(data)
% generation sources from the rows of the sources table that have a name
generation = struct('name', {}, 'species', {}, 'coefficients', {}, 'time', {}, 'rate', {});
for row = 1:size(data, 1)
    name = strtrim(local_text_cell(data{row, 1}));
    if isempty(name)
        continue
    end
    % species separated by ' + ' (with spaces: names can hold + in their charge)
    species = strtrim(regexp(local_text_cell(data{row, 2}), '\s+\+\s+', 'split'));
    coefficients = str2num(local_text_cell(data{row, 3})); %#ok<ST2NM>
    if isempty(coefficients)
        coefficients = ones(1, numel(species));
    end
    rate = local_cell_number(data{row, 4});
    time_on = local_cell_number(data{row, 5});
    time_off = local_cell_number(data{row, 6});
    if time_off > time_on
        source = DK_generation_source(name, species, coefficients, [time_on time_off], [rate rate]);
    else
        source = DK_generation_source(name, species, coefficients, [], rate);
    end
    generation(end+1) = source;
end
end


function transitions = local_transitions(data)
% optical transitions from the rows of the transitions table
transitions = struct('occupied', {}, 'empty', {});
for row = 1:size(data, 1)
    occupied = strtrim(local_text_cell(data{row, 1}));
    empty = strtrim(local_text_cell(data{row, 2}));
    if isempty(occupied) || isempty(empty)
        continue
    end
    transitions(end+1) = struct('occupied', occupied, 'empty', empty);
end
end


function text = local_text_cell(value)
text = value;
if isnumeric(value)
    text = num2str(value);
end
end


function number = local_cell_number(value)
number = value;
if ischar(value)
    number = str2double(value);
end
if isempty(number) || isnan(number)
    number = 0;
end
end
