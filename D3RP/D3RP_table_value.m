function value = D3RP_table_value(times, values, t, side)
% Value at time t of a piecewise-linear table (times, values): linear between
% the points, held at the end values outside them.  A time listed twice is a
% step; side = 'left' gives the value just before the step (left-continuous,
% the default), side = 'after' the value just after it.  Used for the bias
% (conditions.bias_times_s, bias_voltages_V) and light (light_times_s,
% light_factors) protocols of KROGER.D3RP1D_TD.
if nargin < 4
    side = 'left';
end
times = times(:);
values = values(:);
isAfter = strcmp(side, 'after');
if isAfter
    k = find(abs(times - t) <= 1e-12*max(abs(t), 1e-30), 1, 'last');
    if ~isempty(k)
        value = values(k);
        return
    end
end
if t <= times(1)
    value = values(1);
    return
end
if t > times(end)
    value = values(end);
    return
end
k = find(times >= t, 1, 'first');
if t == times(k)
    value = values(k);
    return
end
t0 = times(k - 1);
V0 = values(k - 1);
value = V0 + (values(k) - V0)*(t - t0)/(times(k) - t0);
end
