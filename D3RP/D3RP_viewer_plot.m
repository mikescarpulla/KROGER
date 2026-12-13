function D3RP_viewer_plot(axes_handle, quantity_key, item_indices, time_indices, D3RP_sol, conditions, rates, plot_view)
% Draws the selected curves of a quantity vs position on axes_handle, for
% one output time (one color per curve) or several (color by output time,
% with a colorbar of the times, and line style by curve).
%   quantity_key  see D3RP_viewer_quantities.m
%   item_indices  curves (indices into D3RP_viewer_items)
%   time_indices  output times (indices into D3RP_sol.t)
%   D3RP_sol      result of KROGER.D3RP1D or KROGER.D3RP1D_TD
%   conditions    the conditions of that run (carrier names)
%   rates         D3RP_reaction_rate_profiles output ([] unless 'rates' or
%                 'gross_rates')
%   plot_view     struct: x_axis ('x' or 'depth'), log_x, log_y (signed
%                 quantities are then shown as magnitudes), x_limits and
%                 y_limits ([] = automatic), and optionally x_user_limits
%                 and y_user_limits: [min max] set by the user, NaN for a
%                 side left automatic; they replace that side of x_limits
%                 and y_limits.  With only the x range given, the automatic
%                 y range holds the curves inside it.
quantities = D3RP_viewer_quantities();
quantity = quantities(strcmp({quantities.key}, quantity_key));
item_names = D3RP_viewer_items(quantity_key, D3RP_sol, conditions, rates);
item_indices = item_indices(:)';
time_indices = time_indices(:)';
% a quantity vs time is drawn once (it holds every output time)
if quantity.versus_time
    time_indices = time_indices(end);
end
num_items = numel(item_indices);
num_times = numel(time_indices);
isOverlay = num_times > 1;
isLogY = plot_view.log_y && quantity.log_allowed;
useMagnitude = isLogY && quantity.signed;
line_styles = {'-', '--', ':', '-.'};

hasContent = ~isempty(get(axes_handle, 'Children'));
if hasContent
    legend(axes_handle, 'off');
end
colorbar(axes_handle, 'off');
cla(axes_handle, 'reset');
hold(axes_handle, 'on');
if isOverlay
    colors = local_time_colors(num_times);
else
    colors = lines(max(num_items, 1));
end
legend_handles = zeros(1, num_items);
for n = 1:num_times
    [x_um, values] = D3RP_viewer_series(quantity_key, item_indices, D3RP_sol, rates, time_indices(n), plot_view.x_axis);
    if useMagnitude
        values = abs(values);
    end
    if isLogY
        values(values <= 0) = NaN;
    end
    if plot_view.log_x
        x_um(x_um <= 0) = NaN;
    end
    for m = 1:num_items
        if isOverlay
            line_color = colors(n, :);
            line_style = line_styles{mod(m - 1, numel(line_styles)) + 1};
        else
            line_color = colors(m, :);
            line_style = '-';
        end
        line_handle = plot(axes_handle, x_um, values(:, m), 'LineStyle', line_style, 'Color', line_color, 'LineWidth', 1.3);
        if ~isOverlay
            legend_handles(m) = line_handle;
        end
    end
end
% in an overlay the legend shows the line style of each curve
if isOverlay
    for m = 1:num_items
        line_style = line_styles{mod(m - 1, numel(line_styles)) + 1};
        legend_handles(m) = plot(axes_handle, NaN, NaN, 'LineStyle', line_style, 'Color', [0 0 0], 'LineWidth', 1.3);
    end
end
hold(axes_handle, 'off');

x_scale = 'linear';
if plot_view.log_x
    x_scale = 'log';
end
y_scale = 'linear';
if isLogY
    y_scale = 'log';
end
set(axes_handle, 'XScale', x_scale, 'YScale', y_scale, 'Box', 'on');
grid(axes_handle, 'on');
x_limits = plot_view.x_limits;
y_limits = plot_view.y_limits;
hasUserLimits = isfield(plot_view, 'x_user_limits') && isfield(plot_view, 'y_user_limits');
if hasUserLimits
    % the automatic y range of the curves inside a typed x range
    needsYForXRange = isempty(y_limits) && any(isfinite(plot_view.x_user_limits));
    if needsYForXRange
        [~, y_limits] = D3RP_viewer_limits(quantity_key, item_indices, time_indices, D3RP_sol, rates, plot_view);
    end
    x_limits = local_user_limits(axes_handle, 'XLim', x_limits, plot_view.x_user_limits, plot_view.log_x);
    y_limits = local_user_limits(axes_handle, 'YLim', y_limits, plot_view.y_user_limits, isLogY);
end
if ~isempty(x_limits)
    xlim(axes_handle, x_limits);
end
if ~isempty(y_limits)
    ylim(axes_handle, y_limits);
end
x_label = 'x (\mum)';
if strcmp(plot_view.x_axis, 'depth')
    x_label = 'depth below the front surface (\mum)';
end
if quantity.versus_time
    x_label = 'time (s)';
end
xlabel(axes_handle, x_label);
y_label = quantity.y_label;
if useMagnitude
    y_label = ['|' y_label '|'];
end
ylabel(axes_handle, y_label);
title_label = regexprep(quantity.label, ' vs x$', '');
if isOverlay
    title_text = sprintf('%s, %d output times, %s to %s', title_label, num_times, local_time_text(D3RP_sol.t(time_indices(1))), local_time_text(D3RP_sol.t(time_indices(end))));
else
    title_text = sprintf('%s, t = %s', title_label, local_time_text(D3RP_sol.t(time_indices)));
end
title(axes_handle, title_text);
% the colorbar before the legend (Octave's legend updates itself when a
% colorbar is added afterwards)
if isOverlay
    colormap(axes_handle, colors);
    caxis(axes_handle, [0.5, num_times + 0.5]);
    colorbar_handle = colorbar(axes_handle);
    tick_positions = unique(round(linspace(1, num_times, min(num_times, 6))));
    tick_labels = cell(1, numel(tick_positions));
    for k = 1:numel(tick_positions)
        tick_labels{k} = local_time_text(D3RP_sol.t(time_indices(tick_positions(k))));
    end
    hasTicksProperty = isprop(colorbar_handle, 'Ticks');
    if hasTicksProperty
        set(colorbar_handle, 'Ticks', tick_positions, 'TickLabels', tick_labels);
    else
        set(colorbar_handle, 'YTick', tick_positions, 'YTickLabel', tick_labels);
    end
    hasLabelProperty = isprop(colorbar_handle, 'Label');
    if hasLabelProperty
        set(get(colorbar_handle, 'Label'), 'String', 'output time');
    else
        ylabel(colorbar_handle, 'output time');
    end
end
if num_items > 0
    legend(axes_handle, legend_handles, item_names(item_indices), 'Location', 'best');
end
end

function limits = local_user_limits(axes_handle, limit_property, limits, user_limits, isLog)
% the user's minimum and maximum (NaN = automatic) in place of that side of
% the given limits (or of the automatic ones); unchanged if the result is
% not an increasing range (positive on a log axis)
isGiven = isfinite(user_limits);
if ~any(isGiven)
    return
end
new_limits = limits;
if isempty(new_limits)
    new_limits = get(axes_handle, limit_property);
end
new_limits(isGiven) = user_limits(isGiven);
isUsable = new_limits(2) > new_limits(1) && (~isLog || new_limits(1) > 0);
if isUsable
    limits = new_limits;
end
end

function colors = local_time_colors(num_colors)
% sequential colors from the first to the last output time
hasParula = exist('parula', 'file') == 2 || exist('parula', 'builtin') == 5;
if hasParula
    colors = parula(num_colors);
else
    colors = viridis(num_colors);
end
end

function text = local_time_text(t)
if t == 0
    text = '0 s';
else
    text = sprintf('%.3g s', t);
end
end
