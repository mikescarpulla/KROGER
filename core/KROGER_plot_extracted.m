function KROGER_plot_extracted(axes_handle, extracted, scales)
% Plots a data set in the format of KROGER_loop_extract (used by every KROGER
% GUI window, and usable from scripts):
%   no axis            the value as text
%   one axis           a curve; one curve per item when extracted.separate_items
%                      (legend with the item names); a histogram when the data
%                      set has bin edges (fields bin_lower, bin_upper)
%   two axes           a surface; one surface per item when separate
% scales (optional): struct with log_x, log_y, log_data (true/false), default
% all false except log_data, and reverse_x (true: x decreases to the right,
% e.g. temperature during cooling; default false).
% On a log data scale a curve that is negative everywhere (e.g. an element
% total dominated by vacancies) is drawn as its magnitude, the negative
% points of other curves are left out, and the legend says so; a log axis
% spanning less than a decade gets whole-decade limits, and a linear axis
% of a constant curve (within 1e-6) a range of +-1% around it, so that the
% ticks stay readable.
if nargin < 3
    scales = struct();
end
log_x = local_flag(scales, 'log_x', false);
log_y = local_flag(scales, 'log_y', false);
log_data = local_flag(scales, 'log_data', true);
cla(axes_handle, 'reset');
hold(axes_handle, 'on');
num_axes = numel(extracted.axis_names);
isSeparate = isfield(extracted, 'separate_items') && extracted.separate_items;
item_labels = {extracted.label};
if isSeparate
    item_labels = extracted.items;
end
num_items = numel(item_labels);
legend_labels = item_labels;
isNoted = false;
drawn_data = extracted.data;
isHistogram = isfield(extracted, 'bin_lower') && num_axes == 1;
data_label = sprintf('%s (%s)', extracted.label, extracted.units);
if num_axes == 0
    value_text = sprintf('%.6g  ', extracted.data);
    text(0.5, 0.5, sprintf('%s = %s %s', extracted.label, value_text, extracted.units), 'Parent', axes_handle, 'HorizontalAlignment', 'center', 'Interpreter', 'none');
    axis(axes_handle, 'off');
elseif isHistogram
    data = reshape(extracted.data, [], num_items);
    for item_index = 1:num_items
        [x_steps, y_steps] = local_histogram_steps(extracted.bin_lower(:), extracted.bin_upper(:), data(:, item_index), log_data);
        plot(axes_handle, x_steps, y_steps, '-', 'LineWidth', 1.5);
    end
    xlabel(axes_handle, local_axis_label(extracted, 1), 'Interpreter', 'none');
    ylabel(axes_handle, data_label, 'Interpreter', 'none');
    set(axes_handle, 'XScale', local_scale(log_x), 'YScale', local_scale(log_data));
    grid(axes_handle, 'on');
elseif num_axes == 1
    data = reshape(extracted.data, [], num_items);
    if log_data
        for item_index = 1:num_items
            values = data(:, item_index);
            isAllNegative = any(values < 0) && all(values(isfinite(values)) <= 0);
            if isAllNegative
                data(:, item_index) = -values;
                legend_labels{item_index} = [item_labels{item_index} ' (negative: magnitude shown)'];
                isNoted = true;
            elseif any(values <= 0)
                data(values <= 0, item_index) = NaN;
                if any(values < 0)
                    legend_labels{item_index} = [item_labels{item_index} ' (negative values not shown)'];
                    isNoted = true;
                end
            end
        end
    end
    drawn_data = data;
    % an item named '<name> (equilibrium)' or '<name> (ambient equilibrium)'
    % is drawn dashed in the colour of <name>
    colors = lines(max(num_items, 1));
    color_index = 0;
    item_colors = zeros(num_items, 3);
    isEquilibrium = false(1, num_items);
    for item_index = 1:num_items
        base_name = regexprep(item_labels{item_index}, ' \((ambient )?equilibrium\)$', '');
        isEquilibrium(item_index) = ~strcmp(base_name, item_labels{item_index});
        partner = find(strcmp(item_labels(1:item_index-1), base_name), 1);
        if isEquilibrium(item_index) && ~isempty(partner)
            item_colors(item_index, :) = item_colors(partner, :);
        else
            color_index = color_index + 1;
            item_colors(item_index, :) = colors(color_index, :);
        end
    end
    for item_index = 1:num_items
        if isEquilibrium(item_index)
            plot(axes_handle, extracted.axis_values{1}, data(:, item_index), '--', 'Color', item_colors(item_index, :), 'LineWidth', 1.5);
        else
            plot(axes_handle, extracted.axis_values{1}, data(:, item_index), 'o-', 'Color', item_colors(item_index, :), 'LineWidth', 1.5, 'MarkerSize', 4);
        end
    end
    xlabel(axes_handle, local_axis_label(extracted, 1), 'Interpreter', 'none');
    ylabel(axes_handle, data_label, 'Interpreter', 'none');
    set(axes_handle, 'XScale', local_scale(log_x), 'YScale', local_scale(log_data));
    local_readable_limits(axes_handle, data, log_data);
    grid(axes_handle, 'on');
else
    [x_grid, y_grid] = ndgrid(extracted.axis_values{1}, extracted.axis_values{2});
    colors = lines(max(num_items, 1));
    for item_index = 1:num_items
        surface_data = extracted.data(:, :, item_index);
        if num_items == 1
            surf(axes_handle, x_grid, y_grid, surface_data);
        else
            surf(axes_handle, x_grid, y_grid, surface_data, 'FaceColor', colors(item_index, :), 'FaceAlpha', 0.6, 'EdgeColor', 0.4*colors(item_index, :));
        end
    end
    xlabel(axes_handle, local_axis_label(extracted, 1), 'Interpreter', 'none');
    ylabel(axes_handle, local_axis_label(extracted, 2), 'Interpreter', 'none');
    zlabel(axes_handle, data_label, 'Interpreter', 'none');
    set(axes_handle, 'XScale', local_scale(log_x), 'YScale', local_scale(log_y), 'ZScale', local_scale(log_data));
    if num_items == 1
        colorbar(axes_handle);
    end
    view(axes_handle, 3);
    grid(axes_handle, 'on');
end
hold(axes_handle, 'off');
% on a log scale zero (e.g. a defect left out of the calculation) and
% negative values are not drawn: say so instead of showing empty axes
isLogData = num_axes > 0 && log_data;
hasNothingToDraw = isLogData && ~any(drawn_data(:) > 0);
if hasNothingToDraw
    text(0.5, 0.5, 'All values are zero or negative: nothing to draw on a log scale (untick log).', 'Parent', axes_handle, 'Units', 'normalized', 'HorizontalAlignment', 'center', 'Interpreter', 'none');
end
if local_flag(scales, 'reverse_x', false)
    set(axes_handle, 'XDir', 'reverse');
end
% named items get a legend, also a single one (which element, defect, ...)
if num_axes > 0 && (num_items > 1 || isNoted || isSeparate)
    legend(axes_handle, legend_labels, 'Location', 'best');
end
title(axes_handle, {extracted.label, local_held_text(extracted)}, 'Interpreter', 'none');
end


function local_readable_limits(axes_handle, data, isLog)
% limits for a data range too narrow for readable ticks
values = data(isfinite(data));
if isLog
    values = values(values > 0);
end
if isempty(values)
    return
end
low = min(values);
high = max(values);
if isLog && high/low < 10
    lower_limit = 10^floor(log10(low));
    upper_limit = 10^ceil(log10(high));
    if upper_limit <= lower_limit
        upper_limit = 10*lower_limit;
    end
    ylim(axes_handle, [lower_limit upper_limit]);
elseif ~isLog && high ~= 0 && (high - low) <= 1e-6*max(abs([low high]))
    middle = (low + high)/2;
    ylim(axes_handle, sort(middle*[0.99 1.01]));
end
end


function [x_steps, y_steps] = local_histogram_steps(lower_edges, upper_edges, values, isLog)
% outline of the bars: every bin is a flat step from its lower to its upper edge
num_bins = numel(values);
x_steps = zeros(2*num_bins, 1);
y_steps = zeros(2*num_bins, 1);
x_steps(1:2:end) = lower_edges;
x_steps(2:2:end) = upper_edges;
y_steps(1:2:end) = values;
y_steps(2:2:end) = values;
if isLog
    % empty bins are not drawn on a log scale
    y_steps(y_steps <= 0) = NaN;
end
end


function label = local_axis_label(extracted, axis_index)
label = extracted.axis_names{axis_index};
if ~isempty(extracted.axis_units{axis_index})
    label = sprintf('%s (%s)', extracted.axis_names{axis_index}, extracted.axis_units{axis_index});
end
end


function held = local_held_text(extracted)
parts = cell(1, numel(extracted.fixed_names));
for held_index = 1:numel(extracted.fixed_names)
    value = extracted.fixed_values{held_index};
    if ischar(value)
        parts{held_index} = sprintf('%s = %s', extracted.fixed_names{held_index}, value);
    else
        parts{held_index} = sprintf('%s = %.4g', extracted.fixed_names{held_index}, value);
    end
end
held = strjoin(parts, ', ');
end


function scale = local_scale(isLog)
scale = 'linear';
if isLog
    scale = 'log';
end
end


function value = local_flag(scales, name, default_value)
value = default_value;
if isfield(scales, name)
    value = logical(scales.(name));
end
end
