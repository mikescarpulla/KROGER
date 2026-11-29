function distribution = precips_size_distribution(size_grid, cell_concentrations, type_index)
% Size distribution (histogram) of one precipitate type from the cell
% populations of KROGER.DK (sol.z(:, k)) or KROGER.D3RP1D (a node of prof(k).C).
%   size_grid            from precips_size_grid (sol.precips_size_grid)
%   cell_concentrations  number density of precipitates in every cell
%                        (cm^-3), all precipitate variables or only the
%                        cells of this type
%   type_index           which precipitate type (default 1)
% distribution:
%   name                          precipitate name
%   size_lower, size_upper, size_center   cell sizes (units)
%   radius_lower_nm, radius_upper_nm, radius_center_nm   cell radii (nm)
%   number_per_cell               precipitates in each cell (cm^-3): the histogram
%   number_per_unit_size          number_per_cell / cell width in units (cm^-3)
%   number_per_nm                 number_per_cell / cell width in radius (cm^-3 nm^-1)
%   number_total                  all precipitates of this type (cm^-3)
%   units_total                   units held by them (cm^-3)
%   mean_size, mean_radius_nm     number-weighted means
if nargin < 3
    type_index = 1;
end
grid = size_grid(type_index);
values = cell_concentrations(:);
num_cells = numel(grid.size_center);
if numel(values) ~= num_cells
    values = values(grid.variable_index);
end
distribution.name = grid.name;
distribution.size_lower = grid.size_lower;
distribution.size_upper = grid.size_upper;
distribution.size_center = grid.size_center;
distribution.radius_lower_nm = grid.radius_lower_nm;
distribution.radius_upper_nm = grid.radius_upper_nm;
distribution.radius_center_nm = grid.radius_center_nm;
distribution.number_per_cell = values;
distribution.number_per_unit_size = values./(grid.size_upper - grid.size_lower + 1);
distribution.number_per_nm = values./(grid.radius_upper_nm - grid.radius_lower_nm);
distribution.number_total = sum(values);
distribution.units_total = sum(values.*grid.size_center);
distribution.mean_size = distribution.units_total/max(distribution.number_total, 1e-300);
distribution.mean_radius_nm = sum(values.*grid.radius_center_nm)/max(distribution.number_total, 1e-300);
end
