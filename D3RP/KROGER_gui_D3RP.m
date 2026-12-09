function figure_handle = KROGER_gui_D3RP(settings, results_file)
% Window for KROGER.D3RP1D calculations (1D drift-diffusion-reaction-Poisson anneal of
% a wafer, KROGER.D3RP1D) as functions of depth and time, and their
% analysis, launched from KROGER_gui.
%   KROGER_gui_D3RP(settings)              set up and run
%   KROGER_gui_D3RP([], results_file)      analyze a saved run
% The problem (defect and reaction databases, precipitate definitions) is
% the kinetic setup of the material (KROGER_materials: kinetic_setup); the
% anneal, initial state, ambients, geometry and surfaces are set here (the
% fields the setup already holds are the defaults).  Right: profiles vs depth
% at any output time - defect families, chargestates, bands and Fermi
% levels, element chemical potentials, precipitate number density (cm^-3),
% mean radius and atoms held - the precipitate size distribution
% (histogram) at a chosen depth and time, and depth-integrated totals and
% precipitate densities vs time.  Each selected item is its own curve;
% every plotted data set can be saved as .mat or text (KROGER_loop_export).
% "Explore in the results viewer" opens the run in D3RP_results_viewer
% (band diagrams, concentrations, currents and reaction rates vs depth at
% one or all output times, images and animations).
if nargin < 1
    settings = [];
end
if nargin < 2
    results_file = '';
end
D3RP_sol = [];
element_names = {};
extracted = [];
kinetic_conditions = [];
kinetic_defects = [];
rxns = [];
precips = [];
shown_results_file = '';
quantity_names = {'Defect families vs depth', 'Chargestates and carriers vs depth', 'Bands and Fermi levels vs depth', 'Element chemical potentials vs depth', 'Precipitate number density vs depth', 'Precipitate mean radius vs depth', 'Atoms (units) in precipitates vs depth', 'Precipitate size distribution at a depth', 'Depth-integrated family totals vs time', 'Element totals vs time', 'Precipitate number density vs time at a depth'};

figure_handle = figure('Name', 'KROGER.D3RP1D: profiles vs depth', 'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'figure', 'Units', 'normalized', 'Position', [0.05 0.05 0.9 0.88]);

%% left: the calculation
input_panel = uipanel('Parent', figure_handle, 'Title', 'KROGER.D3RP1D: anneal', 'Units', 'normalized', 'Position', [0.005 0.01 0.33 0.98]);
problem_text = uicontrol(input_panel, 'Style', 'text', 'String', 'No kinetic problem loaded (analysis only).', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.95 0.96 0.045]);
anneal_edit = local_row(input_panel, 0.915, 'anneal temperature (K)', '900');
times_edit = local_row(input_panel, 0.88, 'output times (s)', 'logspace(-6, 3, 19)');
uicontrol(input_panel, 'Style', 'text', 'String', 'initial state', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.845 0.40 0.03]);
init_menu = uicontrol(input_panel, 'Style', 'popupmenu', 'String', {'fullquench', 'equilibrium'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.43 0.845 0.55 0.035]);
init_T_edit = local_row(input_panel, 0.81, 'T initial equilibrium (K)', '1173', 'Temperature of the initial (growth) equilibrium (K)');
ambient_label = uicontrol(input_panel, 'Style', 'text', 'String', 'ambient', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.775 0.96 0.03]);
ambient_init_edit = local_row(input_panel, 0.74, '  initial (growth)', '', 'Ambient of the initial (growth) equilibrium');
ambient_left_edit = local_row(input_panel, 0.705, '  front face', '', 'Ambient at the front face during the anneal');
ambient_right_edit = local_row(input_panel, 0.67, '  back face', '', 'Ambient at the back face during the anneal');
closed_names_edit = local_row(input_panel, 0.635, 'closed elements', '', 'Elements that cannot leave the wafer (their totals stay fixed), separated by spaces');
closed_totals_edit = local_row(input_panel, 0.60, 'their totals (cm^-3)', '', 'One total for each closed element');
direction_help = 'Thickness (um), and the crystallographic direction of the depth (the diffusion direction): (hkl) = normal to a wafer cut on (hkl), e.g. (001) or (-201); [uvw] = lattice direction, e.g. [010]. Used when the setup has diffusion_anisotropy_flag = On; empty = none';
uicontrol(input_panel, 'Style', 'text', 'String', 'thickness (um), direction', 'TooltipString', direction_help, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.565 0.40 0.03]);
thickness_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '200', 'TooltipString', 'thickness (um)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.43 0.565 0.26 0.035]);
direction_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '', 'TooltipString', direction_help, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.71 0.565 0.27 0.035]);
mesh_help = 'Mesh: first cell at the surface h0 (nm), growth ratio between cells, largest cell hmax (um)';
uicontrol(input_panel, 'Style', 'text', 'String', 'mesh h0, ratio, hmax', 'TooltipString', mesh_help, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.53 0.40 0.03]);
h0_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '1', 'TooltipString', 'h0 (nm)', 'Units', 'normalized', 'Position', [0.43 0.53 0.17 0.035]);
ratio_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '1.15', 'TooltipString', 'growth ratio', 'Units', 'normalized', 'Position', [0.62 0.53 0.17 0.035]);
hmax_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '5', 'TooltipString', 'hmax (um)', 'Units', 'normalized', 'Position', [0.81 0.53 0.17 0.035]);
uicontrol(input_panel, 'Style', 'text', 'String', 'mirror symmetry', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.495 0.40 0.03]);
symmetry_menu = uicontrol(input_panel, 'Style', 'popupmenu', 'String', {'Auto', 'On', 'Off'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.43 0.495 0.55 0.035]);
uicontrol(input_panel, 'Style', 'text', 'String', 'surface exchange, v (cm/s)', 'TooltipString', 'Surface exchange: Dirichlet (surface at equilibrium with the ambient) or Robin with the surface velocity v (cm/s)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.46 0.40 0.03]);
exchange_menu = uicontrol(input_panel, 'Style', 'popupmenu', 'String', {'Dirichlet', 'Robin'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.43 0.46 0.30 0.035]);
velocity_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '1', 'Units', 'normalized', 'Position', [0.75 0.46 0.23 0.035]);
uicontrol(input_panel, 'Style', 'text', 'String', 'surface EF (eV)', 'TooltipString', 'Surface Fermi level: reference (bulk, Ec or Ev), then the front and back values relative to it (eV)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.425 0.40 0.03]);
EFs_menu = uicontrol(input_panel, 'Style', 'popupmenu', 'String', {'bulk', 'Ec', 'Ev'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.43 0.425 0.17 0.035]);
EFs_left_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '0', 'Units', 'normalized', 'Position', [0.62 0.425 0.17 0.035]);
EFs_right_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '0', 'Units', 'normalized', 'Position', [0.81 0.425 0.17 0.035]);
uicontrol(input_panel, 'Style', 'text', 'String', 'surface growth', 'TooltipString', 'Surface growth Off/On, the growing element and its sites per formula unit', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.39 0.40 0.03]);
growth_menu = uicontrol(input_panel, 'Style', 'popupmenu', 'String', {'Off', 'On'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.43 0.39 0.17 0.035]);
growth_element_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '', 'Units', 'normalized', 'Position', [0.62 0.39 0.17 0.035]);
growth_sites_edit = uicontrol(input_panel, 'Style', 'edit', 'String', '', 'Units', 'normalized', 'Position', [0.81 0.39 0.17 0.035]);
precips_box = uicontrol(input_panel, 'Style', 'checkbox', 'String', 'precipitates', 'Value', 0, 'Enable', 'off', 'Units', 'normalized', 'Position', [0.02 0.355 0.40 0.03]);
seed_density_edit = local_row(input_panel, 0.32, 'seeds (cm^-3)', '0', 'Seed precipitates present at the start (cm^-3)');
seed_size_edit = local_row(input_panel, 0.285, 'seed size (units)', '1000');
grid_edit = local_row(input_panel, 0.25, 'size grid', '', 'Precipitate size grid: explicit sizes, max size, bin ratio');
uicontrol(input_panel, 'Style', 'text', 'String', 'Defects to simulate (selected)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.215 0.96 0.03]);
defect_list = uicontrol(input_panel, 'Style', 'listbox', 'String', {}, 'Max', 2, 'Min', 0, 'Units', 'normalized', 'Position', [0.02 0.12 0.96 0.095]);
file_edit = local_row(input_panel, 0.08, 'results file', KROGER_results_file('default', 'KROGER_D3RP1D_results.mat'));
uicontrol(input_panel, 'Style', 'pushbutton', 'String', 'Run KROGER.D3RP1D: anneal', 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.02 0.035 0.96 0.04], 'Callback', @on_run);
status_text = uicontrol(input_panel, 'Style', 'text', 'String', '', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 0.0 0.96 0.033]);

%% right: the analysis
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Load results...', 'Units', 'normalized', 'Position', [0.345 0.945 0.09 0.04], 'Callback', @on_load);
results_text = uicontrol(figure_handle, 'Style', 'text', 'String', 'no results', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.44 0.945 0.55 0.035]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Quantity', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.345 0.90 0.06 0.03]);
quantity_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', quantity_names, 'Value', 1, 'Units', 'normalized', 'Position', [0.405 0.90 0.17 0.035], 'Callback', @on_quantity);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Items (one curve each)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.345 0.86 0.23 0.03]);
item_list = uicontrol(figure_handle, 'Style', 'listbox', 'String', {}, 'Max', 2, 'Min', 0, 'Units', 'normalized', 'Position', [0.345 0.42 0.23 0.44]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Output time', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.345 0.375 0.23 0.03]);
time_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'-'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.345 0.34 0.23 0.035]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Depth (um)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.345 0.30 0.09 0.03]);
depth_edit = uicontrol(figure_handle, 'Style', 'edit', 'String', '10', 'Units', 'normalized', 'Position', [0.44 0.30 0.135 0.035]);
histogram_x_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'size distribution vs radius (nm)', 'size distribution vs size (units)'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.345 0.255 0.23 0.035]);
histogram_y_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'number per size cell (cm^-3)', 'number per unit size (cm^-3)', 'number per nm of radius (cm^-3 nm^-1)'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.345 0.215 0.23 0.035]);
log_x_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', 'log x', 'Value', 1, 'Units', 'normalized', 'Position', [0.345 0.175 0.07 0.03]);
log_y_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', 'log y', 'Value', 1, 'Units', 'normalized', 'Position', [0.42 0.175 0.07 0.03]);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Plot', 'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.345 0.12 0.23 0.045], 'Callback', @on_plot);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Save .mat...', 'Units', 'normalized', 'Position', [0.345 0.07 0.074 0.045], 'Callback', {@on_save, '*.mat'});
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Save text...', 'Units', 'normalized', 'Position', [0.423 0.07 0.074 0.045], 'Callback', {@on_save, '*.txt'});
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'To workspace', 'Units', 'normalized', 'Position', [0.501 0.07 0.074 0.045], 'Callback', @on_to_workspace);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Explore in the results viewer...', 'Units', 'normalized', 'Position', [0.345 0.02 0.23 0.045], 'Callback', @on_results_viewer);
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
        isLeftOut = KROGER_kinetic_defects_left_out(kinetic_defects, settings.excluded_defect_names);
        set(defect_list, 'String', names, 'Value', find(~isLeftOut));
        set(problem_text, 'String', sprintf('%s (%s): %d defects (%d left out in the main window), %d precipitate types', material.name, material.kinetic_setup, numel(names), sum(isLeftOut), numel(precips)));
        set(ambient_label, 'String', ['ambient: ' material.ambient_description]);
        set(closed_names_edit, 'String', strjoin(material.closed_element_names, ' '));
        set(closed_totals_edit, 'String', num2str(material.closed_element_totals));
        show_inputs(kinetic_conditions, material.default_ambient);
        if ~isempty(precips)
            set(precips_box, 'Enable', 'on', 'Value', 1);
            set(grid_edit, 'String', sprintf('%g %g %g', precips(1).N_explicit, precips(1).N_max, precips(1).bin_ratio));
        end
    end


    function show_inputs(input_conditions, default_ambient)
        % the fields of a setup or of a loaded run in the input boxes
        set(ambient_init_edit, 'String', local_text(input_conditions, 'ambient_init', default_ambient));
        set(ambient_left_edit, 'String', local_text(input_conditions, 'ambient_left', default_ambient));
        set(ambient_right_edit, 'String', local_text(input_conditions, 'ambient_right', default_ambient));
        if isfield(input_conditions, 'fixed_element_names')
            set(closed_names_edit, 'String', strjoin(cellstr(input_conditions.fixed_element_names), ' '));
            set(closed_totals_edit, 'String', num2str(input_conditions.fixed_element_concs));
        end
        set(anneal_edit, 'String', local_text(input_conditions, 'T_anneal', '900'));
        set(init_T_edit, 'String', local_text(input_conditions, 'T_init', '1173'));
        set(thickness_edit, 'String', local_text(input_conditions, 'thickness_um', '200'));
        set(direction_edit, 'String', local_text(input_conditions, 'depth_direction', ''));
        set(h0_edit, 'String', local_text(input_conditions, 'mesh_h0_nm', '1'));
        set(ratio_edit, 'String', local_text(input_conditions, 'mesh_ratio', '1.15'));
        set(hmax_edit, 'String', local_text(input_conditions, 'mesh_hmax_um', '5'));
        set(velocity_edit, 'String', local_text(input_conditions, 'surface_velocity_cm_s', '1'));
        set(EFs_left_edit, 'String', local_text(input_conditions, 'EFs_left_eV', '0'));
        set(EFs_right_edit, 'String', local_text(input_conditions, 'EFs_right_eV', '0'));
        set(growth_element_edit, 'String', local_text(input_conditions, 'growth_element', ''));
        set(growth_sites_edit, 'String', local_text(input_conditions, 'growth_element_sites', ''));
        local_select(init_menu, input_conditions, 'init_mode');
        local_select(symmetry_menu, input_conditions, 'symmetry_flag');
        local_select(exchange_menu, input_conditions, 'surface_exchange_flag');
        local_select(EFs_menu, input_conditions, 'EFs_ref');
        local_select(growth_menu, input_conditions, 'surface_growth_flag');
        if isfield(input_conditions, 't_out')
            set(times_edit, 'String', local_times_text(input_conditions.t_out));
        end
    end


    function on_run(~, ~)
        if isempty(kinetic_defects)
            errordlg('No kinetic problem: open this window from the KROGER main window with a material.', 'KROGER');
            return
        end
        try
            [run_conditions, run_precips] = local_anneal_conditions();
            file_name = get(file_edit, 'String');
            KROGER_results_file('check', file_name);
        catch input_error
            errordlg(input_error.message, 'KROGER');
            return
        end
        set(status_text, 'String', 'Running (progress in the command window; this can take minutes)...');
        drawnow
        try
            if isempty(run_precips)
                run_sol = KROGER.D3RP1D(run_conditions, kinetic_defects, rxns);
            else
                run_sol = KROGER.D3RP1D(run_conditions, kinetic_defects, rxns, run_precips);
            end
        catch run_error
            set(status_text, 'String', ['The anneal failed: ' run_error.message]);
            return
        end
        saved.D3RP_sol = run_sol;
        saved.conditions = run_conditions;
        saved.defects = kinetic_defects;
        saved.rxns = rxns;
        saved.precips = run_precips;
        try
            save(file_name, '-struct', 'saved', '-v7');
        catch save_error
            % the run is kept in the window even when it cannot be saved
            shown_results_file = '';
            show_results(run_sol, cellstr(kinetic_defects.element_names), 'this run (not saved)');
            set(status_text, 'String', sprintf('Done: %d steps, but not saved: %s', run_sol.nsteps, save_error.message));
            return
        end
        set(status_text, 'String', sprintf('Done: %d steps. Saved to %s', run_sol.nsteps, file_name));
        load_results(file_name);
    end


    function [run_conditions, run_precips] = local_anneal_conditions()
        run_conditions = kinetic_conditions;
        material = settings.material;
        if ~isempty(material.ambient_mu_function)
            run_conditions.ambient_mu_function = material.ambient_mu_function;
        end
        if ~isfield(run_conditions, 'solver')
            run_conditions = local_solver_defaults(run_conditions);
        end
        run_conditions.T_anneal = local_number(anneal_edit, 'Anneal temperature (K)');
        run_conditions.t_out = local_vector(times_edit, 'Output times (s)', 'any');
        init_modes = get(init_menu, 'String');
        run_conditions.init_mode = init_modes{get(init_menu, 'Value')};
        run_conditions.T_init = local_number(init_T_edit, 'T of the initial equilibrium (K)');
        run_conditions.ambient_init = local_vector(ambient_init_edit, 'Initial (growth) ambient');
        run_conditions.ambient_left = local_vector(ambient_left_edit, 'Ambient at the front face');
        run_conditions.ambient_right = local_vector(ambient_right_edit, 'Ambient at the back face');
        run_conditions.fixed_element_names = {};
        run_conditions.fixed_element_concs = [];
        if ~isempty(strtrim(get(closed_names_edit, 'String')))
            run_conditions.fixed_element_names = strsplit(strtrim(get(closed_names_edit, 'String')));
            run_conditions.fixed_element_concs = local_vector(closed_totals_edit, 'Totals of the elements that cannot leave (cm^-3)');
        end
        if numel(run_conditions.fixed_element_names) ~= numel(run_conditions.fixed_element_concs)
            error('Give one total for each element that cannot leave.')
        end
        run_conditions.thickness_um = local_number(thickness_edit, 'Thickness (um)');
        run_conditions.depth_direction = strtrim(get(direction_edit, 'String'));
        hasDirection = ~isempty(run_conditions.depth_direction);
        if hasDirection
            run_conditions.depth_direction = local_direction(run_conditions);
        end
        run_conditions.mesh_h0_nm = local_number(h0_edit, 'Mesh h0 (nm)');
        run_conditions.mesh_ratio = local_number(ratio_edit, 'Mesh ratio');
        run_conditions.mesh_hmax_um = local_number(hmax_edit, 'Mesh hmax (um)');
        symmetry_flags = get(symmetry_menu, 'String');
        run_conditions.symmetry_flag = symmetry_flags{get(symmetry_menu, 'Value')};
        exchange_flags = get(exchange_menu, 'String');
        run_conditions.surface_exchange_flag = exchange_flags{get(exchange_menu, 'Value')};
        run_conditions.surface_velocity_cm_s = local_number(velocity_edit, 'Surface velocity (cm/s)');
        EFs_references = get(EFs_menu, 'String');
        run_conditions.EFs_ref = EFs_references{get(EFs_menu, 'Value')};
        run_conditions.EFs_left_eV = local_number(EFs_left_edit, 'Surface EF at the front face (eV)');
        run_conditions.EFs_right_eV = local_number(EFs_right_edit, 'Surface EF at the back face (eV)');
        growth_flags = get(growth_menu, 'String');
        run_conditions.surface_growth_flag = growth_flags{get(growth_menu, 'Value')};
        if strcmp(run_conditions.surface_growth_flag, 'On')
            run_conditions.growth_element = strtrim(get(growth_element_edit, 'String'));
            run_conditions.growth_element_sites = local_vector(growth_sites_edit, 'Sites of the growth element');
        end
        names = get(defect_list, 'String');
        selected = get(defect_list, 'Value');
        run_conditions.kinetic_defect_list = {};
        if numel(selected) < numel(names)
            run_conditions.kinetic_defect_list = names(selected);
        end
        run_precips = [];
        if get(precips_box, 'Value') == 1
            run_precips = local_size_grid(precips, local_vector(grid_edit, 'Size grid', 'any'));
            run_conditions.precips_init_cells = [];
            seed_density = local_number(seed_density_edit, 'Seed precipitates (cm^-3)');
            if seed_density > 0
                model = kinetic_network(kinetic_defects, run_conditions, run_conditions.T_anneal, rxns);
                cells = precips_setup(run_precips, model, kinetic_defects);
                seed = zeros(sum([cells.nz]), 1);
                seed_size = local_number(seed_size_edit, 'Seed size (units)');
                seed_cell = find(cells(1).cell_a <= seed_size & cells(1).cell_b >= seed_size, 1);
                if isempty(seed_cell)
                    error('The seed size is outside the size grid of %s.', cells(1).name)
                end
                seed(cells(1).off + seed_cell) = seed_density;
                run_conditions.precips_init_cells = seed;
            end
        end
    end


    %% the analysis
    function on_load(~, ~)
        [file_name, path_name] = uigetfile('*.mat', 'KROGER.D3RP1D results');
        if isequal(file_name, 0)
            return
        end
        load_results(fullfile(path_name, file_name));
    end


    function load_results(file_name)
        loaded = load(file_name);
        if ~isfield(loaded, 'D3RP_sol') || ~isfield(loaded.D3RP_sol, 'prof')
            errordlg('This file has no KROGER.D3RP1D result (variable D3RP_sol).', 'KROGER');
            return
        end
        if ~isfield(loaded.D3RP_sol, 'fam_names')
            errordlg('This KROGER.D3RP1D result is from before the GUI (no species names): rerun it.', 'KROGER');
            return
        end
        loaded_element_names = {};
        if isfield(loaded, 'defects')
            loaded_element_names = cellstr(loaded.defects.element_names);
        end
        isAnalysisOnly = isempty(kinetic_defects);
        if isAnalysisOnly && isfield(loaded, 'conditions')
            % the inputs of the loaded run, for reference
            show_inputs(loaded.conditions, '');
            if isfield(loaded, 'defects')
                names = cellstr(loaded.defects.defect_names);
                selected = 1:numel(names);
                if isfield(loaded.conditions, 'kinetic_defect_list') && ~isempty(loaded.conditions.kinetic_defect_list)
                    selected = find(ismember(names, loaded.conditions.kinetic_defect_list));
                end
                set(defect_list, 'String', names, 'Value', selected);
            end
            set(problem_text, 'String', 'Inputs of the loaded run (to run, open this window from the KROGER main window).');
        end
        shown_results_file = file_name;
        show_results(loaded.D3RP_sol, loaded_element_names, file_name);
    end


    function show_results(new_sol, new_element_names, source)
        % the new results, plotted at once with the same quantity and items
        previous_items = get(item_list, 'String');
        previous_selected = {};
        if ~isempty(previous_items)
            previous_items = cellstr(previous_items);
            previous_selected = previous_items(get(item_list, 'Value'));
        end
        D3RP_sol = new_sol;
        element_names = new_element_names;
        num_times = numel(D3RP_sol.t);
        set(results_text, 'String', sprintf('%s: %d output times up to %g s', source, num_times, D3RP_sol.t(end)));
        time_labels = cell(1, num_times);
        for output_index = 1:num_times
            time_labels{output_index} = sprintf('%d: t = %.4g s', output_index, D3RP_sol.t(output_index));
        end
        set(time_menu, 'String', time_labels, 'Value', num_times);
        on_quantity();
        kept = find(ismember(get(item_list, 'String'), previous_selected));
        if ~isempty(kept)
            set(item_list, 'Value', kept);
        end
        on_plot([], [], true);
    end


    function on_quantity(~, ~)
        if isempty(D3RP_sol)
            return
        end
        quantity = get(quantity_menu, 'Value');
        items = local_items(D3RP_sol, element_names, quantity);
        first_item = [];
        if ~isempty(items)
            first_item = 1;
        end
        set(item_list, 'String', items, 'Value', first_item, 'ListboxTop', 1);
        isFamilies = quantity == 1 || quantity == 9;
        if isFamilies
            last_profile = D3RP_sol.prof(end);
            biggest = max(last_profile.Cfam, [], 1);
            set(item_list, 'Value', find(biggest >= 1e-3*max(biggest)));
        end
    end


    function on_plot(~, ~, isQuiet)
        % isQuiet (redrawing after a run or a load): nothing to plot clears
        % the axes instead of showing a dialog
        if nargin < 3
            isQuiet = false;
        end
        if isempty(D3RP_sol)
            errordlg('Run or load a calculation first.', 'KROGER');
            return
        end
        quantity = get(quantity_menu, 'Value');
        selected = get(item_list, 'Value');
        if isempty(selected)
            local_clear_plot(isQuiet, 'Choose at least one item.');
            return
        end
        output_index = get(time_menu, 'Value');
        depth_um = str2double(get(depth_edit, 'String'));
        try
            if quantity == 8
                extracted = local_histogram(D3RP_sol, selected(1), output_index, depth_um, get(histogram_x_menu, 'Value'), get(histogram_y_menu, 'Value'));
            elseif quantity >= 9
                extracted = local_time_series(D3RP_sol, element_names, quantity, selected, depth_um);
            else
                extracted = local_profiles(D3RP_sol, element_names, quantity, selected, output_index);
            end
        catch plot_error
            local_clear_plot(isQuiet, plot_error.message);
            return
        end
        scales.log_x = get(log_x_box, 'Value') == 1;
        scales.log_y = false;
        scales.log_data = get(log_y_box, 'Value') == 1;
        isEnergy = quantity == 3 || quantity == 4;
        if isEnergy
            scales.log_data = false;
        end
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
        assignin('base', 'D3RP_sol', D3RP_sol);
        fprintf('KROGER.D3RP1D: the plotted data are in "extracted", the full result in "D3RP_sol"\n');
    end

    function on_results_viewer(~, ~)
        if isempty(D3RP_sol)
            errordlg('Run an anneal or load results first.', 'KROGER');
            return
        end
        if isempty(shown_results_file)
            % an unsaved run: no reaction rates (they need its conditions, defects and rxns)
            D3RP_results_viewer(D3RP_sol);
        else
            D3RP_results_viewer(shown_results_file);
        end
    end

end


function items = local_items(D3RP_sol, element_names, quantity)
hasPrecips = isfield(D3RP_sol, 'precips_size_grid');
precips_names = {};
if hasPrecips
    precips_names = {D3RP_sol.precips_size_grid.name};
end
if quantity == 1 || quantity == 9
    items = D3RP_sol.fam_names(:);
elseif quantity == 2
    items = D3RP_sol.names(:);
elseif quantity == 3
    items = {'EC'; 'EV'; 'EFn'; 'EFp'};
elseif quantity == 4 || quantity == 10
    items = element_names(local_element_rows(D3RP_sol, element_names));
    items = items(:);
else
    items = precips_names(:);
end
end


function rows = local_element_rows(D3RP_sol, element_names)
% the elements that occur in the simulated defects (the defect database can
% list more elements than the KROGER.D3RP1D problem uses)
rows = (1:numel(element_names))';
hasTotals = isfield(D3RP_sol, 'element_totals') && size(D3RP_sol.element_totals, 1) == numel(element_names);
if hasTotals
    rows = find(any(D3RP_sol.element_totals ~= 0, 2));
end
end


function extracted = local_profiles(D3RP_sol, element_names, quantity, selected, output_index)
% profiles vs depth at one output time, one curve per selected item
profile = D3RP_sol.prof(output_index);
items = local_items(D3RP_sol, element_names, quantity);
units = 'cm^-3';
if quantity == 1
    data = profile.Cfam(:, selected);
    label = 'defect families';
elseif quantity == 2
    data = profile.C(:, selected);
    label = 'chargestates and carriers';
elseif quantity == 3
    bands = [profile.EC(:) profile.EV(:) profile.EFn(:) profile.EFp(:)];
    data = bands(:, selected);
    label = 'bands and Fermi levels';
    units = 'eV';
elseif quantity == 4
    rows = local_element_rows(D3RP_sol, element_names);
    data = profile.mu(:, rows(selected));
    label = 'element chemical potentials';
    units = 'eV';
elseif ~isfield(profile, 'precips_number')
    error('This run has no precipitates.')
elseif quantity == 5
    data = profile.precips_number(:, selected);
    label = 'precipitate number density';
elseif quantity == 6
    data = profile.precips_mean_radius_nm(:, selected);
    label = 'precipitate mean radius';
    units = 'nm';
else
    data = profile.precips_units(:, selected);
    label = 'atoms (units) in precipitates';
end
extracted.data = data;
extracted.axis_names = {'depth'};
extracted.axis_units = {'um'};
extracted.axis_values = {profile.depth_um(:)};
extracted.fixed_names = {'t'};
extracted.fixed_values = {D3RP_sol.t(output_index)};
names = items(selected);
extracted.items = names(:)';
extracted.separate_items = true;
extracted.label = ['KROGER.D3RP1D: ' label];
extracted.units = units;
end


function extracted = local_time_series(D3RP_sol, element_names, quantity, selected, depth_um)
% depth-integrated totals, or precipitates at one depth, vs time
items = local_items(D3RP_sol, element_names, quantity);
num_times = numel(D3RP_sol.t);
extracted.fixed_names = {};
extracted.fixed_values = {};
if quantity == 9
    data = D3RP_sol.areal_fam(selected, :)';
    label = 'depth-integrated family totals';
    units = 'cm^-2';
elseif quantity == 10
    rows = local_element_rows(D3RP_sol, element_names);
    data = D3RP_sol.element_totals(rows(selected), :)';
    label = 'element totals relative to the perfect crystal';
    units = 'cm^-2';
else
    if ~isfield(D3RP_sol.prof(1), 'precips_number')
        error('This run has no precipitates.')
    end
    data = zeros(num_times, numel(selected));
    for output_index = 1:num_times
        profile = D3RP_sol.prof(output_index);
        [~, node] = min(abs(profile.depth_um - depth_um));
        data(output_index, :) = profile.precips_number(node, selected);
    end
    label = 'precipitate number density';
    units = 'cm^-3';
    extracted.fixed_names = {'depth (um)'};
    extracted.fixed_values = {depth_um};
end
extracted.data = data;
extracted.axis_names = {'t'};
extracted.axis_units = {'s'};
extracted.axis_values = {D3RP_sol.t(:)};
names = items(selected);
extracted.items = names(:)';
extracted.separate_items = true;
extracted.label = ['KROGER.D3RP1D: ' label];
extracted.units = units;
end


function extracted = local_histogram(D3RP_sol, type_index, output_index, depth_um, x_choice, y_choice)
% size distribution of one precipitate type at the node nearest a depth
if ~isfield(D3RP_sol, 'precips_size_grid')
    error('This run has no precipitates.')
end
profile = D3RP_sol.prof(output_index);
[~, node] = min(abs(profile.depth_um - depth_um));
grid = D3RP_sol.precips_size_grid(type_index);
cell_concentrations = profile.C(node, D3RP_sol.precips_index(grid.variable_index));
distribution = precips_size_distribution(D3RP_sol.precips_size_grid, cell_concentrations, type_index);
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
extracted.fixed_names = {'t', 'depth (um)', 'total', 'mean radius (nm)'};
extracted.fixed_values = {D3RP_sol.t(output_index), profile.depth_um(node), distribution.number_total, distribution.mean_radius_nm};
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


function conditions = local_solver_defaults(conditions)
% the default KROGER.D3RP1D solver controls (a script that sets fields of conditions)
D3RP_Set_Solver_Defaults
end


function text = local_text(conditions, field, default_text)
% a field of the setup as text for an edit box, or the default
text = default_text;
if ~isfield(conditions, field)
    return
end
value = conditions.(field);
if ischar(value)
    text = value;
elseif isscalar(value)
    text = sprintf('%.6g', value);
else
    text = mat2str(value, 6);
end
end


function text = local_times_text(t_out)
% output times as logspace(...) when they are log-spaced, else as a vector
text = mat2str(t_out(:)', 6);
isLogSpaced = numel(t_out) > 2 && all(t_out > 0) && all(abs(diff(log10(t_out)) - log10(t_out(2)/t_out(1))) < 1e-6);
if isLogSpaced
    text = sprintf('logspace(%.4g, %.4g, %d)', log10(t_out(1)), log10(t_out(end)), numel(t_out));
end
end


function local_select(menu, conditions, field)
% selects the menu entry equal to a field of the setup, if there is one
if ~isfield(conditions, field)
    return
end
choice = find(strcmp(get(menu, 'String'), conditions.(field)));
if ~isempty(choice)
    set(menu, 'Value', choice(1));
end
end


function direction = local_direction(run_conditions)
% checks the depth direction of the anneal (core/crystal_direction_vector.m)
direction = run_conditions.depth_direction;
hasLattice = isfield(run_conditions, 'lattice_constants_A') && isfield(run_conditions, 'lattice_angles_deg');
if hasLattice
    try
        crystal_direction_vector(direction, run_conditions.lattice_constants_A, run_conditions.lattice_angles_deg);
    catch direction_error
        error('Direction: %s', direction_error.message)
    end
end
end


function edit_handle = local_row(parent, bottom, label, value, help_text)
% a short label (the details in help_text, shown as the tooltip) and its field
if nargin < 5
    help_text = '';
end
uicontrol(parent, 'Style', 'text', 'String', label, 'TooltipString', help_text, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.02 bottom 0.40 0.03]);
edit_handle = uicontrol(parent, 'Style', 'edit', 'String', value, 'TooltipString', help_text, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.43 bottom 0.55 0.035]);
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
