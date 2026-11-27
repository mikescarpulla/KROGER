function kbb = precips_sink_strength(precips_cells, precips_data, z, k2_other)
% Total sink strength k (cm^-1) in the Brailsford-Bullough effective medium:
%   k^2 = sum over precipitates of 4*pi*rho_N*C_N*(1 + rho_N*k) + k2_other
% i.e. k^2 - a*k - b = 0 with a = sum 4*pi*rho^2*C, b = sum 4*pi*rho*C + k2_other
% (rho at the cell centres).  k2_other (cm^-2): other sinks (e.g. pi^2/L^2
% for a slab, dislocations).
a = 0;
b = k2_other;
for p = 1:numel(precips_cells)
    zp = z(precips_cells(p).off + (1:precips_cells(p).nz)');
    b = b + 4*pi*sum(precips_data(p).rho_cell.*zp);
    a = a + 4*pi*sum(precips_data(p).rho_cell.^2.*zp);
end
a = max(a, 0);
b = max(b, 0);
kbb = 0.5*(a + sqrt(a^2 + 4*b));
end
