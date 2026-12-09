function [x_limits, y_limits] = D3RP_viewer_limits(quantity_key, item_indices, time_indices, D3RP_sol, rates, plot_view)
% Axis limits that hold every selected curve at every selected output time
% (fixed axes for animations and for comparing times).  plot_view: see
% D3RP_viewer_plot.m (x_axis, log_x, log_y; with x_user_limits, the y
% limits hold only the points inside that x range).  Empty limits when
% nothing finite is plotted.
quantities = D3RP_viewer_quantities();
quantity = quantities(strcmp({quantities.key}, quantity_key));
useMagnitude = plot_view.log_y && quantity.signed && quantity.log_allowed;
isLogY = plot_view.log_y && quantity.log_allowed;
x_low = Inf;
x_high = -Inf;
y_low = Inf;
y_high = -Inf;
for k = time_indices(:)'
    [x_um, values] = D3RP_viewer_series(quantity_key, item_indices, D3RP_sol, rates, k, plot_view.x_axis);
    if useMagnitude
        values = abs(values);
    end
    if isLogY
        values(values <= 0) = NaN;
    end
    if plot_view.log_x
        x_um(x_um <= 0) = NaN;
    end
    hasUserX = isfield(plot_view, 'x_user_limits');
    if hasUserX
        % comparisons with NaN (a side left automatic) are false
        isOutside = x_um < plot_view.x_user_limits(1) | x_um > plot_view.x_user_limits(2);
        values(isOutside, :) = NaN;
    end
    x_finite = x_um(isfinite(x_um));
    y_finite = values(isfinite(values));
    if ~isempty(x_finite)
        x_low = min(x_low, min(x_finite));
        x_high = max(x_high, max(x_finite));
    end
    if ~isempty(y_finite)
        y_low = min(y_low, min(y_finite));
        y_high = max(y_high, max(y_finite));
    end
end
x_limits = [];
hasX = isfinite(x_low) && x_high > x_low;
if hasX
    x_limits = [x_low x_high];
end
y_limits = [];
hasY = isfinite(y_low);
if ~hasY
    return
end
if isLogY
    y_limits = [10^floor(log10(y_low)) 10^ceil(log10(y_high))];
    isSingleDecade = y_limits(2) <= y_limits(1);
    if isSingleDecade
        y_limits(2) = 10*y_limits(1);
    end
else
    margin = 0.05*(y_high - y_low);
    if margin == 0
        margin = max(0.05*abs(y_high), 1e-30);
    end
    y_limits = [y_low - margin, y_high + margin];
end
end
