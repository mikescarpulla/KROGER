%% E15_precipitate_size_distribution.m
% Precipitate number density and size distribution during continuous
% cooling (core/kinetic_SQ.m), from scripts, with the same functions the
% KROGER GUI uses: CdTe with 1e10 cm^-3 Te seed precipitates cooled from
% 1173 K to 900 K at 10 K/s in a 2 mm wafer.  The size distribution at any
% output time comes from precips_size_distribution(sol.precips_size_grid,
% sol.z(:, k)).  Checks:
%   (1) the histogram sums to the precipitate number density of kinetic_SQ
%   (2) the atoms it holds equal the precipitate units of kinetic_SQ
%   (3) number per nm of radius integrates back to the number density
%   (4) the histogram is exported (bin centres, edges and counts) as text
% Placeholders: all reaction and precipitate parameters (CdTe_kinetic_setup).

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))
addpath(fullfile('..', 'D3RP'))

[conditions, defects, rxns, precips] = CdTe_kinetic_setup(true);
conditions.kSQ_time = [0 27.3];
conditions.kSQ_T = [1173 900];
conditions.kSQ_t_out = linspace(0, 27.3, 28);
conditions.ambient_mu_function = 'D3RP_constant_ambient_mu';
conditions.kSQ_mu_T = [900; 1173];
conditions.kSQ_mu = ambient_mu_table(conditions.kSQ_mu_T, [-0.9 0], conditions, defects);
conditions.kSQ_slab_thickness = 0.2;

%% seeds: 1e10 cm^-3 precipitates of about 1000 atoms
model = kinetic_network(defects, conditions, conditions.kSQ_T(1), rxns);
cells = precips_setup(precips, model, defects);
seed = zeros(cells.nz, 1);
seed(find(cells.cell_a <= 1000 & cells.cell_b >= 1000, 1)) = 1e10;
conditions.kSQ_init_precips = seed;

sol = kinetic_SQ(conditions, defects, rxns, precips);
fprintf('%d steps; at %.0f K: %.3e precipitates/cm^3, mean radius %.3f nm\n', sol.nsteps, sol.T(end), sol.precips_number(end), sol.precips_mean_radius_nm(end));

%% size distribution at the end of the cooling
distribution = precips_size_distribution(sol.precips_size_grid, sol.z(:, end));
report_check('(1) histogram total / precips_number - 1', abs(distribution.number_total/sol.precips_number(end) - 1), 1e-12);
report_check('(2) atoms in the histogram / precips_units - 1', abs(distribution.units_total/sol.precips_units(end) - 1), 1e-12);
widths_nm = distribution.radius_upper_nm - distribution.radius_lower_nm;
report_check('(3) integral of number per nm / number - 1', abs(sum(distribution.number_per_nm.*widths_nm)/distribution.number_total - 1), 1e-12);

%% export as a data set (KROGER_loop_export), as the GUI does
histogram.data = distribution.number_per_cell;
histogram.axis_names = {'radius'};
histogram.axis_units = {'nm'};
histogram.axis_values = {distribution.radius_center_nm};
histogram.bin_lower = distribution.radius_lower_nm;
histogram.bin_upper = distribution.radius_upper_nm;
histogram.fixed_names = {'T'};
histogram.fixed_values = {sol.T(end)};
histogram.items = {distribution.name};
histogram.separate_items = false;
histogram.label = 'Te precipitates per size cell';
histogram.units = 'cm^-3';
text_file = fullfile(tempdir, 'KROGER_Te_precipitate_histogram.txt');
KROGER_loop_export(histogram, text_file);
text_lines = strsplit(fileread(text_file), sprintf('\n'));
data_lines = text_lines(~cellfun(@isempty, regexp(text_lines, '^\s*[0-9eE.+-]')));
report_check('(4) exported bins (missing)', numel(distribution.number_per_cell) - numel(data_lines), 0);
fprintf('Histogram written to %s\n', text_file);
