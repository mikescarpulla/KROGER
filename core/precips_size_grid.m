function size_grid = precips_size_grid(precips_cells, unit_radius_cm)
% Size cells of each precipitate type, for reporting the size distribution
% (number density per cell) of the precipitate populations of KROGER.DK and
% KROGER.D3RP1D.  One entry per precipitate type:
%   name           precipitate name
%   size_lower     smallest size (units) in each cell
%   size_upper     largest size (units) in each cell
%   size_center    representative size of each cell (units held per precipitate)
%   radius_lower_nm, radius_upper_nm, radius_center_nm
%                  radii of the sizes above (nm): r = r1*N^(1/3), the
%                  radius of a sphere of N unit volumes
%   variable_index the cell variables of this type among all precipitate
%                  variables (1..total number of cells)
% precips_cells: from precips_setup; unit_radius_cm: radius of one unit
% volume of each type, (3*Omega/(4*pi))^(1/3) (cm).
num_types = numel(precips_cells);
size_grid = struct('name', {}, 'size_lower', {}, 'size_upper', {}, 'size_center', {}, 'radius_lower_nm', {}, 'radius_upper_nm', {}, 'radius_center_nm', {}, 'variable_index', {});
for type_index = 1:num_types
    cells = precips_cells(type_index);
    unit_radius_nm = 1e7*unit_radius_cm(type_index);
    size_grid(type_index).name = cells.name;
    size_grid(type_index).size_lower = cells.cell_a(:);
    size_grid(type_index).size_upper = cells.cell_b(:);
    size_grid(type_index).size_center = cells.cell_Nc(:);
    % the cell edges in radius: lower edge at size a - 1/2, upper at b + 1/2,
    % so neighbouring cells share their edges
    size_grid(type_index).radius_lower_nm = unit_radius_nm*(cells.cell_a(:) - 0.5).^(1/3);
    size_grid(type_index).radius_upper_nm = unit_radius_nm*(cells.cell_b(:) + 0.5).^(1/3);
    size_grid(type_index).radius_center_nm = unit_radius_nm*cells.cell_Nc(:).^(1/3);
    size_grid(type_index).variable_index = cells.off + (1:cells.nz)';
end
end
