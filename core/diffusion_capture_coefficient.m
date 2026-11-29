function D_capture = diffusion_capture_coefficient(D_axes)
% Diffusivity that sets the diffusion-limited capture rate k = 4*pi*rc*D_capture
% of a species (or a pair: the sum of the two tensors) whose diffusion tensor
% has the principal values D_axes(r, :) (one row per species, cm^2/s).
% A sink of radius rc in a medium with D = diag(D1, D2, D3) becomes, after the
% scaling x_i -> x_i/sqrt(D_i), an ellipsoid with semi-axes rc/sqrt(D_i) in a
% medium of unit diffusivity, so
%   D_capture = sqrt(D1*D2*D3)/R_F(1/D1, 1/D2, 1/D3)
% (R_F = Carlson elliptic integral; 1/R_F is the ellipsoid capacitance).
% Equal values give D_capture = D1 exactly; a zero value gives 0 (steady
% capture needs diffusion in all three dimensions).  Capture is fast along a
% fast axis but the walker explores the volume slowly, so quasi-1D diffusers
% (V_Ga along c in beta-Ga2O3) have D_capture far below their largest D_i.
% With Coulomb interaction the rate also uses kinetic_bernoulli of the
% isotropic Coulomb energy at rc (an approximation for anisotropic D).
nRows = size(D_axes, 1);
D_capture = zeros(nRows, 1);
for r = 1:nRows
    d = D_axes(r, :);
    isEqual = d(1) == d(2) && d(2) == d(3);
    if isEqual
        D_capture(r) = d(1);
        continue
    end
    isZero = ~(min(d) > 0);
    if isZero
        continue
    end
    Dmax = max(d);
    scaled = d/Dmax;
    D_capture(r) = Dmax*sqrt(scaled(1)*scaled(2)*scaled(3))/local_carlson_RF(1/scaled(1), 1/scaled(2), 1/scaled(3));
end
end


function rf = local_carlson_RF(x, y, z)
% Carlson's symmetric elliptic integral R_F(x, y, z) = 1/2 int_0^Inf
% dt/sqrt((t+x)(t+y)(t+z)) by the duplication theorem (relative error
% below 1e-15 at the stopping tolerance used here)
tolerance = 0.0025;
for iteration = 1:200
    sqrt_x = sqrt(x);
    sqrt_y = sqrt(y);
    sqrt_z = sqrt(z);
    lambda = sqrt_x*(sqrt_y + sqrt_z) + sqrt_y*sqrt_z;
    x = 0.25*(x + lambda);
    y = 0.25*(y + lambda);
    z = 0.25*(z + lambda);
    average = (x + y + z)/3;
    dx = (average - x)/average;
    dy = (average - y)/average;
    dz = (average - z)/average;
    isConverged = max(abs([dx dy dz])) < tolerance;
    if isConverged
        break
    end
end
e2 = dx*dy - dz^2;
e3 = dx*dy*dz;
rf = (1 + (e2/24 - 0.1 - 3*e3/44)*e2 + e3/14)/sqrt(average);
end
