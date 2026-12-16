function cells = D3RP_profile_cell_integrals(xTable, values, x)
% Integral of the piecewise-linear profile (xTable, values; zero outside the
% table) over each control volume of the nodes x (cm), exact.  An infinite
% end of xTable is a uniform value over the whole wafer.  Used by
% D3RP_defect_generation_source.m.  Python:
% pykroger.d3rp.defect_generation.profile_cell_integrals.
x = x(:);
xTable = xTable(:);
values = values(:);
J = numel(x);
edges = [x(1); 0.5*(x(2:end) + x(1:end-1)); x(end)];
lo = max(xTable(1), edges(1));
hi = min(xTable(end), edges(end));
cells = zeros(J, 1);
if ~(hi > lo)
    return
end
inside = xTable(xTable > lo & xTable < hi);
clipped = min(max(edges, lo), hi);
points = unique([lo; hi; inside; clipped]);
if isinf(xTable(1)) || isinf(xTable(end))
    profile = repmat(values(1), numel(points), 1);
else
    profile = interp1(xTable, values, points, 'linear');
end
cumulative = [0; cumsum(0.5*(profile(2:end) + profile(1:end-1)).*diff(points))];
atEdges = interp1(points, cumulative, clipped, 'linear');
cells = diff(atEdges);
end
