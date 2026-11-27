function figure_handle = KROGER_gui_continuous_cooling(settings, results_file)
% Window for continuous-cooling calculations (kinetic sequential quench,
% core/kinetic_SQ.m) and their analysis, launched from KROGER_gui.
%   KROGER_gui_continuous_cooling(settings)                set up and run
%   KROGER_gui_continuous_cooling([], results_file)        analyze a saved run
% The problem (defect and reaction databases, precipitate definitions) is
% the kinetic setup of the material (KROGER_materials: kinetic_setup).  Left:
% the temperature history T(t), the ambient, the elements that cannot leave,
% the sinks (slab thickness, other sinks), precipitates with optional seeds,
% and the defects to simulate.  Right: the results vs temperature or time -
% defect families, chargestates, Fermi level, element totals (each selected
% item is its own curve, optionally with the equilibrium for comparison),
% the precipitate number density (cm^-3), mean radius and atoms held, and
% the precipitate size distribution (histogram) at any output time.  Every
% plotted data set can be saved as .mat or text (KROGER_loop_export).
if nargin < 1
    settings = [];
end
if nargin < 2
    results_file = '';
end
sol = [];
extracted = [];
kinetic_conditions = [];
kinetic_defects = [];
rxns = [];
precips = [];
quantity_names = {'Defect families', 'Chargestates and carriers', 'Fermi level', 'Element totals in defects', 'Precipitate number density', 'Precipitate mean radius', 'Atoms (units) in precipitates', 'Precipitate size distribution'};

figure_handle = figure('Name', 'KROGER: continuous cooling', 'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'figure', 'Units', 'normalized', 'Position', [0.05 0.07 0.9 0.85]);

%% left: the calculation
input_panel = uipanel('Parent', figure_handle, 'Title', 'Cooling calculation', 'Units', 'normalized', 'Position', [0.005 0.01 0.33 0.98]);
problem_text = uicontrol(input_panel, 'Style', 'text', 'String', 'No kinetic problem loaded (analysis only).', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.94 0.96 0.05]);
time_edit = local_row(input_panel, 0.895, 'times (s)', '[0 873]');
temperature_edit = local_row(input_panel, 0.85, 'temperatures (K)', '[1173 300]');
uicontrol(input_panel, 'Style', 'text', 'String', 'T start, T end (K), rate (K/s)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.805 0.40 0.035]);
start_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '1173', 'Units', 'normalized', 'Position', [0.43 0.805 0.12 0.04]);
end_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '300', 'Units', 'normalized', 'Position', [0.56 0.805 0.12 0.04]);
rate_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '1', 'Units', 'normalized', 'Position', [0.69 0.805 0.12 0.04]);
uicontrol(input_panel, 'Style', 'pushbutton', 'String', 'Fill', 'Units', 'normalized', 'Position', [0.82 0.805 0.16 0.04], 'Callback', @on_fill);
output_edit = local_row(input_panel, 0.76, 'output points', '101');
ambient_label = uicontrol(input_panel, 'Style', 'text', 'String', 'ambient', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.715 0.40 0.035]);
ambient_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '', 'Units', 'normalized', 'Position', [0.43 0.715 0.55 0.04]);
closed_names_edit = local_row(input_panel, 0.67, 'elements that cannot leave', '');
closed_totals_edit = local_row(input_panel, 0.625, '... their totals (cm^-3)', '');
slab_edit = local_row(input_panel, 0.58, 'slab thickness (cm; Inf = no surfaces)', '0.1');
k2_edit = local_row(input_panel, 0.535, 'other sink strength k2 (cm^-2)', '0');
precips_box = uicontrol(input_panel, 'Style', 'checkbox', 'String', 'precipitates', 'Value', 0, 'Enable', 'off', 'Units', 'normalized', 'Position', [0.02 0.49 0.96 0.04]);
seed_density_edit = local_row(input_panel, 0.445, 'seed precipitates (cm^-3)', '0');
seed_size_edit = local_row(input_panel, 0.40, 'seed size (units)', '1000');
grid_edit = local_row(input_panel, 0.355, 'size grid: explicit sizes, max size, bin ratio', '');
uicontrol(input_panel, 'Style', 'text', 'String', 'Defects to simulate (selected)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.315 0.96 0.035]);
defect_list = uicontrol(input_panel, 'Style', 'listbox', 'String', {}, 'Max', 2, 'Min', 0, 'Units', 'normalized', 'Position', [0.02 0.14 0.96 0.175]);
file_edit = local_row(input_panel, 0.09, 'results file', fullfile(pwd, 'KROGER_cooling_results.mat'));
uicontrol(input_panel, 'Style', 'pushbutton', 'String', 'Run the cooling', 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.02 0.035 0.96 0.045], 'Callback', @on_run);
status_text = uicontrol(input_panel, 'Style', 'text', 'String', '', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.0 0.96 0.035]);

%% right: the analysis
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Load results...', 'Units', 'normalized', 'Position', [0.345 0.945 0.09 0.04], 'Callback', @on_load);
results_text = uicontrol(figure_handle, 'Style', 'text', 'String', 'no results', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.44 0.945 0.55 0.035]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Quantity', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.345 0.90 0.06 0.03]);
quantity_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', quantity_names, 'Value', 1, 'Units', 'normalized', 'Position', [0.405 0.90 0.17 0.035], 'Callback', @on_quantity);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Items (one curve each)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.345 0.86 0.23 0.03]);
item_list = uicontrol(figure_handle, 'Style', 'listbox', 'String', {}, 'Max', 2, 'Min', 0, 'Units', 'normalized', 'Position', [0.345 0.42 0.23 0.44]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'x axis', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.345 0.375 0.06 0.03]);
x_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'temperature (K)', 'time (s)'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.405 0.375 0.17 0.035]);
equilibrium_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', 'with the equilibrium at each T', 'Value', 0, 'Units', 'normalized', 'Position', [0.345 0.335 0.23 0.035]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Size distribution at', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.345 0.29 0.23 0.03]);
time_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'-'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.345 0.255 0.23 0.035]);
histogram_x_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'vs radius (nm)', 'vs size (units)'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.345 0.215 0.23 0.035]);
histogram_y_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'number per size cell (cm^-3)', 'number per unit size (cm^-3)', 'number per nm of radius (cm^-3 nm^-1)'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.345 0.175 0.23 0.035]);
log_x_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', 'log x', 'Value', 0, 'Units', 'normalized', 'Position', [0.345 0.135 0.07 0.03]);
log_y_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', 'log y', 'Value', 1, 'Units', 'normalized', 'Position', [0.42 0.135 0.07 0.03]);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Plot', 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.345 0.085 0.23 0.045], 'Callback', @on_plot);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Save .mat...', 'Units', 'normalized', 'Position', [0.345 0.035 0.074 0.045], 'Callback', {@on_save, '*.mat'});
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Save text...', 'Units', 'normalized', 'Position', [0.423 0.035 0.074 0.045], 'Callback', {@on_save, '*.txt'});
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'To workspace', 'Units', 'normalized', 'Position', [0.501 0.035 0.074 0.045], 'Callback', @on_to_workspace);
plot_axes = axes('Parent', figure_handle, 'Units', 'normalized', 'Position', [0.63 0.08 0.35 0.82]);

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
        set(defect_list, 'String', names, 'Value', find(~ismember(names, settings.excluded_defect_names)));
        set(problem_text, 'String', sprintf('%s (%s): %d defects, %d reactions, %d precipitate types', material.name, material.kinetic_setup, numel(names), local_count_reactions(rxns), numel(precips)));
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
    end


    function on_fill(~, ~)
        T_start = str2double(get(start_edit, 'String'));
        T_end = str2double(get(end_edit, 'String'));
        rate = str2double(get(rate_edit, 'String'));
        duration = abs(T_start - T_end)/rate;
        set(time_edit, 'String', mat2str([0 duration], 6));
        set(temperature_edit, 'String', mat2str([T_start T_end], 6));
    end


    function on_run(~, ~)
        if isempty(kinetic_defects)
            errordlg('No kinetic problem: open this window from the KROGER main window with a material.', 'KROGER');
            return
        end
        try
            run_conditions = local_cooling_conditions();
        catch input_error
            errordlg(input_error.message, 'KROGER');
            return
        end
        run_precips = [];
        if get(precips_box, 'Value') == 1
            try
                run_precips = local_size_grid(precips, local_vector(grid_edit));
            catch input_error
                errordlg(input_error.message, 'KROGER');
                return
            end
            seed_density = local_number(seed_density_edit);
            if seed_density > 0
                run_conditions.kSQ_init_precips = local_seed_cells(run_conditions, run_precips, seed_density, local_number(seed_size_edit));
            end
        end
        set(status_text, 'String', 'Running (this can take minutes)...');
        drawnow
        try
            cooling_sol = kinetic_SQ(run_conditions, kinetic_defects, rxns, run_precips);
        catch run_error
            set(status_text, 'String', ['The cooling failed: ' run_error.message]);
            return
        end
        saved.sol = cooling_sol;
        saved.conditions = run_conditions;
        saved.defects = kinetic_defects;
        saved.rxns = rxns;
        saved.precips = run_precips;
        file_name = get(file_edit, 'String');
        save(file_name, '-struct', 'saved', '-v7');
        set(status_text, 'String', sprintf('Done: %d steps. Saved to %s', cooling_sol.nsteps, file_name));
        load_results(file_name);
    end


    function run_conditions = local_cooling_conditions()
        run_conditions = kinetic_conditions;
        material = settings.material;
        if ~isempty(material.ambient_mu_function)
            run_conditions.ambient_mu_function = material.ambient_mu_function;
        end
        times = local_vector(time_edit);
        temperatures = local_vector(temperature_edit);
        if numel(times) ~= numel(temperatures) || numel(times) < 2
            error('Give the same number (at least 2) of times and temperatures.')
        end
        num_outputs = round(local_number(output_edit));
        run_conditions.kSQ_time = times(:)';
        run_conditions.kSQ_T = temperatures(:)';
        run_conditions.kSQ_t_out = linspace(times(1), times(end), num_outputs);
        run_conditions.fixed_element_names = strsplit(strtrim(get(closed_names_edit, 'String')));
        run_conditions.fixed_element_concs = local_vector(closed_totals_edit);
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
        ambient = local_vector(ambient_edit);
        run_conditions.kSQ_mu_T = linspace(min(temperatures), max(temperatures), 46)';
        run_conditions.kSQ_mu = ambient_mu_table(run_conditions.kSQ_mu_T, ambient, run_conditions, kinetic_defects);
        run_conditions.kSQ_slab_thickness = local_number(slab_edit);
        run_conditions.kSQ_k2_extra = local_number(k2_edit);
        run_conditions.kSQ_verbose = 0;
    end


    function seed = local_seed_cells(run_conditions, run_precips, seed_density, seed_size)
        model = kinetic_network(kinetic_defects, run_conditions, run_conditions.kSQ_T(1), rxns);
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
            errordlg('This file has no continuous-cooling result (variable sol of kinetic_SQ).', 'KROGER');
            return
        end
        sol = loaded.sol;
        set(results_text, 'String', sprintf('%s: %g to %g K in %g s, %d outputs', file_name, sol.T(1), sol.T(end), sol.t(end) - sol.t(1), numel(sol.t)));
        time_labels = cell(1, numel(sol.t));
        for output_index = 1:numel(sol.t)
            time_labels{output_index} = sprintf('%d: t = %.4g s, T = %.1f K', output_index, sol.t(output_index), sol.T(output_index));
        end
        set(time_menu, 'String', time_labels, 'Value', numel(sol.t));
        on_quantity();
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


    function on_plot(~, ~)
        if isempty(sol)
            errordlg('Run or load a calculation first.', 'KROGER');
            return
        end
        quantity = get(quantity_menu, 'Value');
        selected = get(item_list, 'Value');
        if isempty(selected)
            errordlg('Choose at least one item.', 'KROGER');
            return
        end
        try
            if quantity == 8
                extracted = local_histogram(sol, selected(1), get(time_menu, 'Value'), get(histogram_x_menu, 'Value'), get(histogram_y_menu, 'Value'));
            else
                extracted = local_curves(sol, quantity, selected, get(x_menu, 'Value'), get(equilibrium_box, 'Value') == 1);
            end
        catch plot_error
            errordlg(plot_error.message, 'KROGER');
            return
        end
        scales.log_x = get(log_x_box, 'Value') == 1;
        scales.log_y = false;
        scales.log_data = get(log_y_box, 'Value') == 1 && quantity ~= 3;
        % cooling runs from left to right on a temperature axis
        scales.reverse_x = quantity < 8 && get(x_menu, 'Value') == 1;
        KROGER_plot_extracted(plot_axes, extracted, scales);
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
        assignin('base', 'cooling_sol', sol);
        fprintf('KROGER continuous cooling: the plotted data are in "extracted", the full result in "cooling_sol"\n');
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
    items = cellstr(sol.element_names);
    items = items(:);
elseif hasPrecips
    items = sol.precips_names(:);
else
    items = {};
end
end


function extracted = local_curves(sol, quantity, selected, x_choice, withEquilibrium)
% the selected items of one quantity vs temperature or time, one curve each
items = local_items(sol, quantity);
if quantity >= 5 && ~isfield(sol, 'precips_names')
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
    data = sol.element_totals_defects(selected, :)';
    label = 'element totals in defects';
elseif quantity == 5
    data = sol.precips_number(selected, :)';
    label = 'precipitate number density';
elseif quantity == 6
    data = sol.precips_mean_radius_nm(selected, :)';
    label = 'precipitate mean radius';
    units = 'nm';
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
    names = [names strcat(names, ' (equilibrium)')];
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
extracted.label = ['continuous cooling: ' label];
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


function edit_handle = local_row(parent, bottom, label, value)
uicontrol(parent, 'Style', 'text', 'String', label, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 bottom 0.40 0.035]);
edit_handle = uicontrol(parent, 'Style', 'edit', 'String', value, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.43 bottom 0.55 0.04]);
end


function value = local_vector(edit_handle)
value = str2num(get(edit_handle, 'String')); %#ok<ST2NM>
end


function value = local_number(edit_handle)
value = str2double(get(edit_handle, 'String'));
if isnan(value)
    value = str2num(get(edit_handle, 'String')); %#ok<ST2NM>
end
if isempty(value) || numel(value) ~= 1
    error('Cannot read "%s" as one number.', get(edit_handle, 'String'))
end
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
