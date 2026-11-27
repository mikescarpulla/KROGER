function figure_handle = KROGER_loop_viewer(results_file)
% Window for looking at KROGER loop results (KROGER_loop_calculation) and
% extracting lower-dimensional data sets from them.
%   KROGER_loop_viewer                 opens the window; use "Load results"
%   KROGER_loop_viewer(results_file)   opens it with a results .mat file
% Steps in the window:
%   1. Load a results file.  The viewer lists its dimensions: temperature
%      (when the run had more than one T) and every looped variable.
%   2. Choose the stage (equilibrium or full quench), the table
%      (chargestates, defects, groups, carriers, elements) and one or more
%      items (several items are summed, e.g. all V_Ga chargestates).
%   3. For every dimension choose its role: x axis, y axis, or held at one
%      of its values.  One axis plots a curve, two axes a surface.
%   4. Plot, then save the data set as .mat or as an ASCII text file, or
%      copy it to the workspace (variable "extracted").
% The extraction and saving are done by KROGER_loop_extract and
% KROGER_loop_export, which can also be used from scripts.
results = [];
dimension_controls = struct('label', {}, 'role', {}, 'value', {});
extracted = [];

figure_handle = figure('Name', 'KROGER loop viewer', 'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'figure', 'Units', 'normalized', 'Position', [0.1 0.1 0.8 0.75]);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Load results...', 'Units', 'normalized', 'Position', [0.01 0.94 0.10 0.045], 'Callback', @on_load);
file_text = uicontrol(figure_handle, 'Style', 'text', 'String', 'no results loaded', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.12 0.94 0.85 0.04]);

uicontrol(figure_handle, 'Style', 'text', 'String', 'Stage', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.01 0.89 0.08 0.03]);
stage_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'equilibrium'}, 'Units', 'normalized', 'Position', [0.09 0.89 0.22 0.035], 'Callback', @on_table_change);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Table', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.01 0.85 0.08 0.03]);
table_menu = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'cs'}, 'Units', 'normalized', 'Position', [0.09 0.85 0.22 0.035], 'Callback', @on_table_change);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Items (several are summed)', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.01 0.81 0.30 0.03]);
item_list = uicontrol(figure_handle, 'Style', 'listbox', 'String', {}, 'Max', 2, 'Min', 0, 'Units', 'normalized', 'Position', [0.01 0.52 0.30 0.29]);
uicontrol(figure_handle, 'Style', 'text', 'String', 'Dimensions: role and held value', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.01 0.48 0.30 0.03]);

log_x_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', 'log x', 'Value', 0, 'Units', 'normalized', 'Position', [0.01 0.15 0.09 0.03]);
log_y_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', 'log y', 'Value', 0, 'Units', 'normalized', 'Position', [0.11 0.15 0.09 0.03]);
log_data_box = uicontrol(figure_handle, 'Style', 'checkbox', 'String', 'log data', 'Value', 1, 'Units', 'normalized', 'Position', [0.21 0.15 0.10 0.03]);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Plot', 'Units', 'normalized', 'Position', [0.01 0.09 0.30 0.05], 'Callback', @on_plot);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Save .mat...', 'Units', 'normalized', 'Position', [0.01 0.03 0.095 0.05], 'Callback', @on_save_mat);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'Save text...', 'Units', 'normalized', 'Position', [0.112 0.03 0.095 0.05], 'Callback', @on_save_text);
uicontrol(figure_handle, 'Style', 'pushbutton', 'String', 'To workspace', 'Units', 'normalized', 'Position', [0.214 0.03 0.096 0.05], 'Callback', @on_to_workspace);
plot_axes = axes('Parent', figure_handle, 'Units', 'normalized', 'Position', [0.40 0.10 0.57 0.78]);

if nargin > 0 && ~isempty(results_file)
    load_results(results_file);
end


    function on_load(~, ~)
        [file_name, path_name] = uigetfile('*.mat', 'KROGER loop results');
        if isequal(file_name, 0)
            return
        end
        load_results(fullfile(path_name, file_name));
    end


    function load_results(results_file)
        loaded = load(results_file);
        if ~isfield(loaded, 'results')
            errordlg('This file has no variable "results" from KROGER_loop_calculation.', 'KROGER loop viewer');
            return
        end
        results = loaded.results;
        set(file_text, 'String', sprintf('%s   (dimensions: %s)', results_file, strjoin(local_dimension_labels(results), ', ')));
        stages = {};
        if isfield(results, 'equilibrium')
            stages{end+1} = 'equilibrium';
        end
        if isfield(results, 'fullquench')
            stages{end+1} = 'fullquench';
        end
        set(stage_menu, 'String', stages, 'Value', 1);
        build_dimension_controls();
        on_table_change();
    end


    function build_dimension_controls()
        for control_index = 1:numel(dimension_controls)
            delete(dimension_controls(control_index).label);
            delete(dimension_controls(control_index).role);
            delete(dimension_controls(control_index).value);
        end
        dimension_controls = struct('label', {}, 'role', {}, 'value', {});
        labels = local_dimension_labels(results);
        values = [{results.T} results.loop_values];
        num_dimensions = numel(labels);
        sizes = cellfun(@numel, values);
        varying = find(sizes > 1);
        default_x = 1;
        loop_varying = varying(varying > 1);
        if ~isempty(loop_varying)
            default_x = loop_varying(1);
        elseif ~isempty(varying)
            default_x = varying(1);
        end
        row_height = 0.33/max(num_dimensions, 1);
        row_height = min(row_height, 0.045);
        for dimension = 1:num_dimensions
            row_bottom = 0.47 - dimension*row_height;
            value_strings = arrayfun(@(v) sprintf('%.4g', v), values{dimension}, 'UniformOutput', false);
            role = 3;
            if dimension == default_x
                role = 1;
            end
            dimension_controls(dimension).label = uicontrol(figure_handle, 'Style', 'text', 'String', labels{dimension}, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0.01 row_bottom 0.11 row_height*0.9]);
            dimension_controls(dimension).role = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', {'x axis', 'y axis', 'held at'}, 'Value', role, 'Units', 'normalized', 'Position', [0.12 row_bottom 0.08 row_height*0.9]);
            dimension_controls(dimension).value = uicontrol(figure_handle, 'Style', 'popupmenu', 'String', value_strings, 'Value', 1, 'Units', 'normalized', 'Position', [0.21 row_bottom 0.10 row_height*0.9]);
        end
    end


    function on_table_change(~, ~)
        if isempty(results)
            return
        end
        stages = get(stage_menu, 'String');
        stage = stages{get(stage_menu, 'Value')};
        tables = fieldnames(results.(stage));
        current_tables = get(table_menu, 'String');
        current_table = current_tables{min(get(table_menu, 'Value'), numel(current_tables))};
        table_value = find(strcmp(tables, current_table));
        if isempty(table_value)
            table_value = 1;
        end
        set(table_menu, 'String', tables, 'Value', table_value);
        set(item_list, 'String', results.item_names.(tables{table_value}), 'Value', 1, 'ListboxTop', 1);
    end


    function on_plot(~, ~)
        if isempty(results)
            return
        end
        stages = get(stage_menu, 'String');
        stage = stages{get(stage_menu, 'Value')};
        tables = get(table_menu, 'String');
        table = tables{get(table_menu, 'Value')};
        items = get(item_list, 'Value');
        if isempty(items)
            errordlg('Choose at least one item.', 'KROGER loop viewer');
            return
        end
        num_dimensions = numel(dimension_controls);
        roles = zeros(1, num_dimensions);
        fixed_indices = ones(1, num_dimensions);
        for dimension = 1:num_dimensions
            roles(dimension) = get(dimension_controls(dimension).role, 'Value');
            fixed_indices(dimension) = get(dimension_controls(dimension).value, 'Value');
        end
        x_dimension = find(roles == 1);
        y_dimension = find(roles == 2);
        if numel(x_dimension) > 1 || numel(y_dimension) > 1
            errordlg('Choose at most one x axis and one y axis.', 'KROGER loop viewer');
            return
        end
        if isempty(x_dimension) && ~isempty(y_dimension)
            x_dimension = y_dimension;
            y_dimension = [];
        end
        axis_dimensions = [x_dimension y_dimension];
        extracted = KROGER_loop_extract(results, stage, table, items, axis_dimensions, fixed_indices);
        draw(extracted);
    end


    function draw(data_set)
        cla(plot_axes, 'reset');
        num_axes = numel(data_set.axis_names);
        held_text = local_held_text(data_set);
        if num_axes == 0
            text(0.5, 0.5, sprintf('%s = %.6g %s', data_set.label, data_set.data, data_set.units), 'Parent', plot_axes, 'HorizontalAlignment', 'center');
            axis(plot_axes, 'off');
        elseif num_axes == 1
            plot(plot_axes, data_set.axis_values{1}, data_set.data, 'o-', 'LineWidth', 1.5);
            xlabel(plot_axes, local_axis_label(data_set, 1));
            ylabel(plot_axes, sprintf('%s (%s)', data_set.label, data_set.units), 'Interpreter', 'none');
            set(plot_axes, 'XScale', local_scale(log_x_box), 'YScale', local_scale(log_data_box));
            grid(plot_axes, 'on');
        else
            [x_grid, y_grid] = ndgrid(data_set.axis_values{1}, data_set.axis_values{2});
            surf(plot_axes, x_grid, y_grid, data_set.data);
            xlabel(plot_axes, local_axis_label(data_set, 1));
            ylabel(plot_axes, local_axis_label(data_set, 2));
            zlabel(plot_axes, sprintf('%s (%s)', data_set.label, data_set.units), 'Interpreter', 'none');
            set(plot_axes, 'XScale', local_scale(log_x_box), 'YScale', local_scale(log_y_box), 'ZScale', local_scale(log_data_box));
            colorbar(plot_axes);
            grid(plot_axes, 'on');
        end
        title(plot_axes, {data_set.label, held_text}, 'Interpreter', 'none');
    end


    function on_save_mat(~, ~)
        save_data('*.mat');
    end


    function on_save_text(~, ~)
        save_data('*.txt');
    end


    function save_data(pattern)
        if isempty(extracted)
            errordlg('Plot a data set first.', 'KROGER loop viewer');
            return
        end
        [file_name, path_name] = uiputfile(pattern, 'Save the extracted data');
        if isequal(file_name, 0)
            return
        end
        KROGER_loop_export(extracted, fullfile(path_name, file_name));
    end


    function on_to_workspace(~, ~)
        if isempty(extracted)
            errordlg('Plot a data set first.', 'KROGER loop viewer');
            return
        end
        assignin('base', 'extracted', extracted);
        fprintf('KROGER loop viewer: the plotted data are in the workspace variable "extracted"\n');
    end

end


function labels = local_dimension_labels(results)
names = results.dimension_names;
units = [{'K'} results.loop_units];
labels = cell(1, numel(names));
for dimension = 1:numel(names)
    labels{dimension} = names{dimension};
    if ~isempty(units{dimension})
        labels{dimension} = sprintf('%s (%s)', names{dimension}, units{dimension});
    end
end
end


function label = local_axis_label(data_set, axis_index)
label = data_set.axis_names{axis_index};
if ~isempty(data_set.axis_units{axis_index})
    label = sprintf('%s (%s)', data_set.axis_names{axis_index}, data_set.axis_units{axis_index});
end
end


function held = local_held_text(data_set)
parts = cell(1, numel(data_set.fixed_names));
for held_index = 1:numel(data_set.fixed_names)
    parts{held_index} = sprintf('%s = %.4g', data_set.fixed_names{held_index}, data_set.fixed_values{held_index});
end
held = strjoin(parts, ', ');
end


function scale = local_scale(check_box)
scale = 'linear';
if get(check_box, 'Value') == 1
    scale = 'log';
end
end
