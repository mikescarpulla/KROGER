function figure_handle = D3RP_results_viewer(varargin)
% Results viewer for KROGER.D3RP1D and KROGER.D3RP1D_TD runs: profiles vs
% position at any output time, or at all output times on one plot, of
%   1) the band diagram (band edges and quasi-Fermi levels),
%   2) species concentrations, and defect family totals,
%   3) currents carried by each species (with the displacement and total
%      current), and particle fluxes (the only record of neutral species),
%   4) net reaction rates, and gross (forward + backward) rates, recomputed
%      from the stored concentrations with the solver's rate constants
%      (D3RP_reaction_rate_profiles.m; net rates below the round-off of the
%      gross rate are shown as 0),
% with linear or log axes and typed minimum and maximum of either axis
% (blank = automatic), each plot savable as an image (.png, .jpg, .tif,
% .pdf, .eps, .svg, .fig), an animation over the output times in the
% window, and the animation savable as a video (.mp4, .avi) or an animated
% .gif.
%   D3RP_results_viewer                     opens an empty viewer ("Open results...")
%   D3RP_results_viewer(file_name)          a .mat file holding a run (D3RP_sol, result or
%                                           sol) and its conditions, defects and rxns
%   D3RP_results_viewer(D3RP_sol)           a run in the workspace, without reaction rates
%   D3RP_results_viewer(D3RP_sol, conditions, defects, rxns)
%                                           a run in the workspace, e.g. after
%                                           examples/E22: D3RP_results_viewer(result, conditions, defects, rxns)
% Without defects and rxns everything but the reaction rates can be shown.
% Returns the figure handle.  The plots are drawn by D3RP_viewer_plot.m,
% the files written by D3RP_viewer_save_image.m and D3RP_viewer_save_video.m.
D3RP_sol = [];
conditions = [];
defects = [];
rxns = [];
rates = [];
source_name = '';
quantities = D3RP_viewer_quantities();
time_index = 1;
isAnimating = false;
stopRequested = false;
hasLimitProblem = false;
figure_size_px = [1000 650];
resolution_dpi = 150;

figure_handle = figure('Name', 'KROGER.D3RP1D results viewer', 'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'figure', 'Units', 'normalized', 'Position', [0.06 0.08 0.88 0.82], 'Color', [0.94 0.94 0.94], 'CloseRequestFcn', @on_close);

%% left: controls
panel = uipanel('Parent', figure_handle, 'Title', 'Results', 'Units', 'normalized', 'Position', [0.005 0.01 0.27 0.98]);
uicontrol(panel, 'Style', 'pushbutton', 'String', 'Open results...', 'Units', 'normalized', 'Position', [0.03 0.945 0.46 0.04], 'Callback', @on_open);
save_results_button = uicontrol(panel, 'Style', 'pushbutton', 'String', 'Save results...', 'TooltipString', 'Save the run shown (solution, conditions, defects, rxns) as a .mat file', 'Enable', 'off', 'Units', 'normalized', 'Position', [0.51 0.945 0.46 0.04], 'Callback', @on_save_results);
source_text = uicontrol(panel, 'Style', 'text', 'String', 'No results loaded.', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.03 0.875 0.94 0.065]);
uicontrol(panel, 'Style', 'text', 'String', 'Plot', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.03 0.84 0.94 0.03]);
quantity_menu = uicontrol(panel, 'Style', 'popupmenu', 'String', {quantities.label}, 'Value', 1, 'Units', 'normalized', 'Position', [0.03 0.805 0.94 0.035], 'Callback', @on_quantity);
uicontrol(panel, 'Style', 'text', 'String', 'Curves (Ctrl/Shift-click for several)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.03 0.77 0.94 0.03]);
item_list = uicontrol(panel, 'Style', 'listbox', 'String', {}, 'Max', 2, 'Min', 0, 'Units', 'normalized', 'Position', [0.03 0.575 0.94 0.195], 'Callback', @on_redraw);
uicontrol(panel, 'Style', 'pushbutton', 'String', 'All', 'Units', 'normalized', 'Position', [0.03 0.53 0.30 0.035], 'Callback', @on_select_all);
uicontrol(panel, 'Style', 'pushbutton', 'String', 'Largest', 'TooltipString', 'The largest curves at the last output time', 'Units', 'normalized', 'Position', [0.35 0.53 0.30 0.035], 'Callback', @on_select_largest);
uicontrol(panel, 'Style', 'pushbutton', 'String', 'None', 'Units', 'normalized', 'Position', [0.67 0.53 0.30 0.035], 'Callback', @on_select_none);

uicontrol(panel, 'Style', 'text', 'String', 'Output time', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.03 0.495 0.94 0.03]);
time_slider = uicontrol(panel, 'Style', 'slider', 'Min', 0, 'Max', 1, 'Value', 0, 'Enable', 'off', 'Units', 'normalized', 'Position', [0.03 0.46 0.94 0.035], 'Callback', @on_time);
time_text = uicontrol(panel, 'Style', 'text', 'String', '-', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.03 0.43 0.94 0.03]);
all_times_box = uicontrol(panel, 'Style', 'checkbox', 'String', 'All output times on one plot, every', 'Value', 0, 'Units', 'normalized', 'Position', [0.03 0.395 0.72 0.03], 'Callback', @on_redraw);
stride_edit = uicontrol(panel, 'Style', 'edit', 'String', '1', 'TooltipString', 'Use every n-th output time (the last one is always included)', 'Units', 'normalized', 'Position', [0.77 0.39 0.20 0.035], 'Callback', @on_redraw);

uicontrol(panel, 'Style', 'text', 'String', 'Position', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.03 0.355 0.25 0.03]);
x_axis_menu = uicontrol(panel, 'Style', 'popupmenu', 'String', {'x (um), front surface at 0', 'depth below the front surface (um)'}, 'Value', 1, 'Units', 'normalized', 'Position', [0.28 0.355 0.69 0.035], 'Callback', @on_redraw);
log_x_box = uicontrol(panel, 'Style', 'checkbox', 'String', 'log x', 'Value', 0, 'Units', 'normalized', 'Position', [0.03 0.32 0.22 0.03], 'Callback', @on_redraw);
log_y_box = uicontrol(panel, 'Style', 'checkbox', 'String', 'log y', 'TooltipString', 'Signed quantities (currents, fluxes, rates) are then shown as magnitudes', 'Value', 0, 'Units', 'normalized', 'Position', [0.26 0.32 0.22 0.03], 'Callback', @on_redraw);
fixed_axes_box = uicontrol(panel, 'Style', 'checkbox', 'String', 'same axes for all times', 'Value', 0, 'Units', 'normalized', 'Position', [0.49 0.32 0.48 0.03], 'Callback', @on_redraw);
limits_tip = 'Leave blank for automatic; with only the x range given, the automatic y range fits the curves inside it';
uicontrol(panel, 'Style', 'text', 'String', 'x from', 'HorizontalAlignment', 'left', 'TooltipString', limits_tip, 'Units', 'normalized', 'Position', [0.03 0.28 0.20 0.03]);
x_min_edit = uicontrol(panel, 'Style', 'edit', 'String', '', 'TooltipString', limits_tip, 'Units', 'normalized', 'Position', [0.24 0.275 0.30 0.035], 'Callback', @on_redraw);
uicontrol(panel, 'Style', 'text', 'String', 'to', 'HorizontalAlignment', 'center', 'Units', 'normalized', 'Position', [0.55 0.28 0.10 0.03]);
x_max_edit = uicontrol(panel, 'Style', 'edit', 'String', '', 'TooltipString', limits_tip, 'Units', 'normalized', 'Position', [0.66 0.275 0.31 0.035], 'Callback', @on_redraw);
uicontrol(panel, 'Style', 'text', 'String', 'y from', 'HorizontalAlignment', 'left', 'TooltipString', limits_tip, 'Units', 'normalized', 'Position', [0.03 0.24 0.20 0.03]);
y_min_edit = uicontrol(panel, 'Style', 'edit', 'String', '', 'TooltipString', limits_tip, 'Units', 'normalized', 'Position', [0.24 0.235 0.30 0.035], 'Callback', @on_redraw);
uicontrol(panel, 'Style', 'text', 'String', 'to', 'HorizontalAlignment', 'center', 'Units', 'normalized', 'Position', [0.55 0.24 0.10 0.03]);
y_max_edit = uicontrol(panel, 'Style', 'edit', 'String', '', 'TooltipString', limits_tip, 'Units', 'normalized', 'Position', [0.66 0.235 0.31 0.035], 'Callback', @on_redraw);
uicontrol(panel, 'Style', 'pushbutton', 'String', 'Save image...', 'TooltipString', 'Save the plot shown as .png, .jpg, .tif, .pdf, .eps, .svg or .fig', 'Units', 'normalized', 'Position', [0.03 0.19 0.46 0.04], 'Callback', @on_save_image);
uicontrol(panel, 'Style', 'pushbutton', 'String', 'Post-run checks', 'TooltipString', 'Show the pass/fail table of the post-run solution checks of the run shown', 'Units', 'normalized', 'Position', [0.51 0.19 0.46 0.04], 'Callback', @on_show_checks);

uicontrol(panel, 'Style', 'text', 'String', 'Animation over the output times', 'FontWeight', 'bold', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.03 0.155 0.94 0.03]);
uicontrol(panel, 'Style', 'text', 'String', 'frames per second', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.03 0.12 0.50 0.03]);
frame_rate_edit = uicontrol(panel, 'Style', 'edit', 'String', '5', 'Units', 'normalized', 'Position', [0.55 0.12 0.20 0.035]);
accumulate_box = uicontrol(panel, 'Style', 'checkbox', 'String', 'keep the earlier times on each frame', 'Value', 0, 'Units', 'normalized', 'Position', [0.03 0.085 0.94 0.03]);
animate_button = uicontrol(panel, 'Style', 'pushbutton', 'String', 'Animate', 'Units', 'normalized', 'Position', [0.03 0.04 0.46 0.04], 'Callback', @on_animate);
uicontrol(panel, 'Style', 'pushbutton', 'String', 'Save video...', 'TooltipString', 'Save the animation as .mp4, .avi or animated .gif', 'Units', 'normalized', 'Position', [0.51 0.04 0.46 0.04], 'Callback', @on_save_video);
status_text = uicontrol(panel, 'Style', 'text', 'String', '', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.03 0.003 0.94 0.033]);

%% right: the plot
plot_axes = axes('Parent', figure_handle, 'Units', 'normalized', 'Position', [0.34 0.09 0.56 0.84]);

%% inputs
isFileName = nargin == 1 && ischar(varargin{1});
if isFileName
    load_results_file(varargin{1});
elseif nargin >= 1
    D3RP_sol = varargin{1};
    if nargin >= 2
        conditions = varargin{2};
    end
    if nargin >= 3
        defects = varargin{3};
    end
    if nargin >= 4
        rxns = varargin{4};
    end
    show_results('workspace');
end

    %% callbacks
    function on_open(~, ~)
        [file, folder] = uigetfile({'*.mat', 'KROGER.D3RP1D results (*.mat)'}, 'Open results');
        isCancelled = isequal(file, 0);
        if isCancelled
            return
        end
        load_results_file(fullfile(folder, file));
    end

    function on_save_results(~, ~)
        [file, folder] = uiputfile({'*.mat', 'MATLAB data (*.mat)'}, 'Save results', 'D3RP_results.mat');
        isCancelled = isequal(file, 0);
        if isCancelled
            return
        end
        saved.D3RP_sol = D3RP_sol;
        saved.conditions = conditions;
        saved.defects = defects;
        saved.rxns = rxns;
        save(fullfile(folder, file), '-struct', 'saved', '-v7');
        set_status(['Saved ' file]);
    end

    function on_show_checks(~, ~)
        if isempty(D3RP_sol)
            set_status('No results loaded.');
            return
        end
        hasChecks = isfield(D3RP_sol, 'checks') && ~isempty(D3RP_sol.checks);
        if ~hasChecks
            set_status('This run holds no post-run checks.');
            return
        end
        report = D3RP_solution_check_format(D3RP_sol.checks);
        lines = regexp(report, '\n', 'split');
        checks_figure = figure('Name', ['Post-run checks: ' source_name], 'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'none');
        uicontrol(checks_figure, 'Style', 'edit', 'Max', 2, 'Min', 0, 'Enable', 'inactive', 'HorizontalAlignment', 'left', 'FontName', 'FixedWidth', 'String', lines, 'Units', 'normalized', 'Position', [0.01 0.01 0.98 0.98]);
    end

    function on_quantity(~, ~)
        show_items();
        redraw();
    end

    function on_redraw(~, ~)
        redraw();
    end

    function on_select_all(~, ~)
        set(item_list, 'Value', 1:numel(get(item_list, 'String')));
        redraw();
    end

    function on_select_largest(~, ~)
        quantity_key = current_quantity_key();
        set(item_list, 'Value', D3RP_viewer_default_items(quantity_key, D3RP_sol, conditions, rates, 6));
        redraw();
    end

    function on_select_none(~, ~)
        set(item_list, 'Value', []);
        redraw();
    end

    function on_time(~, ~)
        time_index = round(get(time_slider, 'Value'));
        set(time_slider, 'Value', time_index);
        show_time();
        redraw();
    end

    function on_save_image(~, ~)
        if isempty(D3RP_sol)
            return
        end
        filters = {'*.png', 'PNG image (*.png)'; '*.jpg', 'JPEG image (*.jpg)'; '*.tif', 'TIFF image (*.tif)'; '*.pdf', 'PDF (*.pdf)'; '*.eps', 'EPS (*.eps)'; '*.svg', 'SVG (*.svg)'; '*.fig', 'MATLAB figure (*.fig)'};
        default_name = sprintf('D3RP_%s.png', current_quantity_key());
        [file, folder, filter_index] = uiputfile(filters, 'Save image', default_name);
        isCancelled = isequal(file, 0);
        if isCancelled
            return
        end
        file_name = local_with_extension(fullfile(folder, file), filters{filter_index, 1}(2:end));
        set_status('Saving the image...');
        try
            D3RP_viewer_save_image(file_name, current_quantity_key(), selected_items(), selected_times(), D3RP_sol, conditions, rates, current_view());
            set_status(['Saved ' file_name]);
        catch save_error
            set_status(['Could not save the image: ' save_error.message]);
        end
    end

    function on_animate(~, ~)
        if isAnimating
            stopRequested = true;
            return
        end
        if isempty(D3RP_sol)
            return
        end
        frame_times = animation_times();
        plot_view = current_view();
        [plot_view.x_limits, plot_view.y_limits] = D3RP_viewer_limits(current_quantity_key(), selected_items(), frame_times, D3RP_sol, rates, plot_view);
        frame_rate = local_frame_rate(frame_rate_edit);
        accumulate = get(accumulate_box, 'Value') == 1;
        isAnimating = true;
        stopRequested = false;
        set(animate_button, 'String', 'Stop');
        for n = 1:numel(frame_times)
            isStopped = stopRequested || ~ishandle(figure_handle);
            if isStopped
                break
            end
            time_index = frame_times(n);
            set(time_slider, 'Value', time_index);
            show_time();
            shown_times = time_index;
            if accumulate
                shown_times = frame_times(1:n);
            end
            D3RP_viewer_plot(plot_axes, current_quantity_key(), selected_items(), shown_times, D3RP_sol, conditions, rates, plot_view);
            drawnow;
            pause(1/frame_rate);
        end
        isAnimating = false;
        stopRequested = false;
        if ishandle(figure_handle)
            set(animate_button, 'String', 'Animate');
            redraw();
        end
    end

    function on_save_video(~, ~)
        if isempty(D3RP_sol)
            return
        end
        filters = {'*.mp4', 'MPEG-4 video (*.mp4)'; '*.avi', 'Motion JPEG AVI (*.avi)'; '*.gif', 'Animated GIF (*.gif)'};
        default_name = sprintf('D3RP_%s.mp4', current_quantity_key());
        [file, folder, filter_index] = uiputfile(filters, 'Save video', default_name);
        isCancelled = isequal(file, 0);
        if isCancelled
            return
        end
        file_name = local_with_extension(fullfile(folder, file), filters{filter_index, 1}(2:end));
        set_status('Writing the video...');
        try
            num_frames = D3RP_viewer_save_video(file_name, current_quantity_key(), selected_items(), animation_times(), D3RP_sol, conditions, rates, current_view(), local_frame_rate(frame_rate_edit), get(accumulate_box, 'Value') == 1);
            set_status(sprintf('Saved %s (%d frames)', file_name, num_frames));
        catch video_error
            set_status(['Could not save the video: ' video_error.message]);
        end
    end

    function on_close(~, ~)
        stopRequested = true;
        delete(figure_handle);
    end

    %% helpers
    function load_results_file(file_name)
        set_status(['Loading ' file_name '...']);
        loaded = load(file_name);
        solution_name = local_solution_name(loaded);
        if isempty(solution_name)
            set_status([file_name ' holds no KROGER.D3RP1D solution (a struct with prof and t)']);
            return
        end
        D3RP_sol = loaded.(solution_name);
        conditions = local_field(loaded, 'conditions');
        defects = local_field(loaded, 'defects');
        rxns = local_field(loaded, 'rxns');
        [~, name, extension] = fileparts(file_name);
        show_results([name extension]);
    end

    function show_results(name)
        source_name = name;
        rates = [];
        num_times = numel(D3RP_sol.t);
        time_index = num_times;
        info = sprintf('%s: %d output times, %s to %s', source_name, num_times, local_time_text(D3RP_sol.t(1)), local_time_text(D3RP_sol.t(end)));
        canComputeRates = ~isempty(defects) && ~isempty(rxns) && ~isempty(conditions);
        if ~canComputeRates
            info = [info ' (no defects/rxns: no reaction rates)'];
        end
        set(source_text, 'String', info);
        set(save_results_button, 'Enable', 'on');
        hasSeveralTimes = num_times > 1;
        if hasSeveralTimes
            set(time_slider, 'Min', 1, 'Max', num_times, 'Value', time_index, 'SliderStep', [1 min(10, num_times - 1)]/(num_times - 1), 'Enable', 'on');
        else
            set(time_slider, 'Min', 0, 'Max', 1, 'Value', 1, 'Enable', 'off');
        end
        show_time();
        show_items();
        redraw();
        set_status('');
    end

    function show_items()
        if isempty(D3RP_sol)
            return
        end
        quantity_key = current_quantity_key();
        needsRates = any(strcmp(quantity_key, {'rates', 'gross_rates'})) && isempty(rates);
        if needsRates
            canComputeRates = ~isempty(defects) && ~isempty(rxns) && ~isempty(conditions);
            if ~canComputeRates
                set(item_list, 'String', {}, 'Value', []);
                set_status('Reaction rates need the conditions, defects and rxns of the run.');
                return
            end
            set_status('Computing the reaction rates at every output time...');
            rates = D3RP_reaction_rate_profiles(D3RP_sol, conditions, defects, rxns);
            set_status('');
        end
        item_names = D3RP_viewer_items(quantity_key, D3RP_sol, conditions, rates);
        selection = D3RP_viewer_default_items(quantity_key, D3RP_sol, conditions, rates, 6);
        % the list shows the names without their TeX braces
        set(item_list, 'String', regexprep(item_names, '[{}]', ''), 'Value', selection, 'ListboxTop', 1);
        if isempty(item_names)
            set_status('This run holds no data for that plot.');
        end
    end

    function show_time()
        num_times = numel(D3RP_sol.t);
        set(time_text, 'String', sprintf('output %d of %d: t = %s', time_index, num_times, local_time_text(D3RP_sol.t(time_index))));
    end

    function redraw()
        if isempty(D3RP_sol)
            return
        end
        items = selected_items();
        if isempty(items)
            hasContent = ~isempty(get(plot_axes, 'Children'));
            if hasContent
                legend(plot_axes, 'off');
            end
            colorbar(plot_axes, 'off');
            cla(plot_axes, 'reset');
            return
        end
        try
            D3RP_viewer_plot(plot_axes, current_quantity_key(), items, selected_times(), D3RP_sol, conditions, rates, current_view());
        catch plot_error
            set_status(['Could not plot: ' plot_error.message]);
        end
    end

    function quantity_key = current_quantity_key()
        quantity_key = quantities(get(quantity_menu, 'Value')).key;
    end

    function items = selected_items()
        items = get(item_list, 'Value');
        num_names = numel(get(item_list, 'String'));
        items = items(items >= 1 & items <= num_names);
    end

    function times = selected_times()
        showAll = get(all_times_box, 'Value') == 1;
        times = time_index;
        if showAll
            times = animation_times();
        end
    end

    function times = animation_times()
        num_times = numel(D3RP_sol.t);
        stride = max(1, round(str2double(get(stride_edit, 'String'))));
        if ~isfinite(stride)
            stride = 1;
        end
        times = 1:stride:num_times;
        if times(end) ~= num_times
            times(end+1) = num_times;
        end
    end

    function plot_view = current_view()
        x_axis_keys = {'x', 'depth'};
        plot_view.x_axis = x_axis_keys{get(x_axis_menu, 'Value')};
        plot_view.log_x = get(log_x_box, 'Value') == 1;
        plot_view.log_y = get(log_y_box, 'Value') == 1;
        plot_view.x_limits = [];
        plot_view.y_limits = [];
        [plot_view.x_user_limits, plot_view.y_user_limits] = user_limits(plot_view);
        plot_view.figure_size_px = figure_size_px;
        plot_view.resolution_dpi = resolution_dpi;
        useFixedAxes = get(fixed_axes_box, 'Value') == 1;
        if useFixedAxes
            [plot_view.x_limits, plot_view.y_limits] = D3RP_viewer_limits(current_quantity_key(), selected_items(), animation_times(), D3RP_sol, rates, plot_view);
        end
    end

    function [x_user_limits, y_user_limits] = user_limits(plot_view)
        % the minimum and maximum typed for each axis (NaN = automatic);
        % entries that cannot be used are reported and left automatic
        [x_user_limits, x_problem] = local_read_limits(x_min_edit, x_max_edit, plot_view.log_x, 'x');
        isLogY = plot_view.log_y && quantities(get(quantity_menu, 'Value')).log_allowed;
        [y_user_limits, y_problem] = local_read_limits(y_min_edit, y_max_edit, isLogY, 'y');
        problems = [x_problem y_problem];
        if ~isempty(problems)
            set_status(strtrim(problems));
        elseif hasLimitProblem
            set_status('');
        end
        hasLimitProblem = ~isempty(problems);
    end

    function set_status(message)
        if ishandle(status_text)
            set(status_text, 'String', message);
            drawnow;
        end
    end
end

function solution_name = local_solution_name(loaded)
% the variable holding the solution: D3RP_sol, result or sol, else any
% struct with prof and t
solution_name = '';
preferred = {'D3RP_sol', 'result', 'sol', 'solution'};
names = [preferred, fieldnames(loaded)'];
for k = 1:numel(names)
    candidate = names{k};
    isSolution = isfield(loaded, candidate) && isstruct(loaded.(candidate)) && isfield(loaded.(candidate), 'prof') && isfield(loaded.(candidate), 't');
    if isSolution
        solution_name = candidate;
        return
    end
end
end

function value = local_field(loaded, name)
value = [];
if isfield(loaded, name)
    value = loaded.(name);
end
end

function file_name = local_with_extension(file_name, extension)
% the extension of the chosen filter when the name has none
[folder, name, given_extension] = fileparts(file_name);
if isempty(given_extension)
    file_name = fullfile(folder, [name extension]);
end
end

function frame_rate = local_frame_rate(frame_rate_edit)
frame_rate = str2double(get(frame_rate_edit, 'String'));
isValid = isfinite(frame_rate) && frame_rate > 0;
if ~isValid
    frame_rate = 5;
end
end

function text = local_time_text(t)
if t == 0
    text = '0 s';
else
    text = sprintf('%.3g s', t);
end
end

function [limits, problem] = local_read_limits(min_edit, max_edit, isLog, axis_name)
% [min max] typed in two edit boxes, NaN where blank or unusable
limits = [str2double(strtrim(get(min_edit, 'String'))) str2double(strtrim(get(max_edit, 'String')))];
typed = {strtrim(get(min_edit, 'String')), strtrim(get(max_edit, 'String'))};
problem = '';
for side = 1:2
    isNotNumber = ~isempty(typed{side}) && ~isfinite(limits(side));
    if isNotNumber
        problem = sprintf('%s limit "%s" is not a number (automatic). ', axis_name, typed{side});
        limits(side) = NaN;
    end
    isNotPositive = isLog && limits(side) <= 0;
    if isNotPositive
        problem = sprintf('%s limits must be positive on a log axis (automatic). ', axis_name);
        limits(side) = NaN;
    end
end
isReversed = all(isfinite(limits)) && limits(2) <= limits(1);
if isReversed
    problem = sprintf('%s: the minimum must be below the maximum (automatic). ', axis_name);
    limits = [NaN NaN];
end
end
