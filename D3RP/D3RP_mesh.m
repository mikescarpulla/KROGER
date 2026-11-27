function mesh = D3RP_mesh(conditions, symmetric)
% 1D vertex-centered finite-volume mesh across the wafer thickness.
% Geometric refinement at the surface(s): first spacing mesh_h0_nm, growth
% ratio mesh_ratio, capped at mesh_hmax_um.  If symmetric, only the half
% wafer 0..L/2 is meshed and x = L/2 is a mirror (zero flux, zero field).
L = conditions.thickness_um*1e-4;
h0 = conditions.mesh_h0_nm*1e-7;
r = conditions.mesh_ratio;
hmax = conditions.mesh_hmax_um*1e-4;
Lh = L/2;
x = 0;
h = h0;
while x(end) + h < Lh
    x(end+1) = x(end) + h;
    h = min(h*r, hmax);
end
gapLast = Lh - x(end);
isTiny = gapLast < 0.3*h;
if isTiny
    x(end) = Lh;
else
    x(end+1) = Lh;
end
if ~symmetric
    x = [x, L - fliplr(x(1:end-1))];
end
mesh.x = x;
mesh.J = numel(x);
mesh.h = diff(x);
V = zeros(1, mesh.J);
V(1:end-1) = V(1:end-1) + mesh.h/2;
V(2:end) = V(2:end) + mesh.h/2;
mesh.V = V;
mesh.symmetric = symmetric;
mesh.L0 = x(end);    % position of the last node at t = 0 (back surface, or mirror plane)
end
