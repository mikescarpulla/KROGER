%% E13_loop_Ga2O3_pO2_and_Sn.m
% KROGER_loop_calculation on beta-Ga2O3: equilibrium at 1500..1000 K swept
% over the O2 partial pressure (X) and the total Sn content (Y), with the Ga
% vacancies, V_Ga-V_O complexes and O vacancies grouped.  The results are
% [num_T, num_items, num_pO2, num_Sn] arrays, saved to a .mat file that
% KROGER_loop_viewer opens.  Checks:
%   (1) the result arrays have the expected sizes
%   (2) one loop point equals a direct defect_equilibrium_dark solve
%   (3) every point holds its target Sn total
%   (4) KROGER_loop_extract gives V_Ga vs pO2 (a curve) and V_Ga vs pO2 and
%       T (a surface), and KROGER_loop_export writes them as ASCII and .mat

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'Ga2O3'))

%% the complete problem: Ga2O3 with a fixed Sn total (Newton solver)
[conditions, defects] = KROGER_Ga2O3_default_conditions(1500:-100:1000);
iSn = find(strcmp(cellstr(defects.element_names), 'Sn'));
conditions.fixed_conc_flag(iSn) = 1;
conditions.num_fixed_elements = 1;
conditions.indices_of_fixed_elements = iSn;
conditions.fixed_conc_values(iSn) = 1e17;
conditions.search_method_flag = 'Newton';

%% the loop variables: pO2 (outer, X) and the Sn total (inner, Y)
loop_variables(1).name = 'pO2';
loop_variables(1).units = 'atm';
loop_variables(1).values = logspace(-8, 0, 5);
loop_variables(1).apply = @KROGER_Ga2O3_set_pO2;
loop_variables(2).name = 'Sn total';
loop_variables(2).units = 'cm^-3';
loop_variables(2).values = [1e16 1e17 1e18];
loop_variables(2).field = 'fixed_conc_values';
loop_variables(2).index = iSn;

%% grouping and options
options.grouping = defect_groups_from_patterns(defects, {'V_Ga', 'V_Ga-V_O', 'V_O'}, {'^V_\{Ga[^-]*$', '^V_\{Ga.*-.*V_\{O', '^V_\{O[^-]*$'});
options.fullquench_flag = 'On';
options.save_file = fullfile(tempdir, 'KROGER_loop_Ga2O3_pO2_Sn.mat');
options.quiet_flag = 'On';
tic;
results = KROGER_loop_calculation(conditions, defects, loop_variables, options);
fprintf('%d points x %d temperatures in %.1f s; saved to %s\n', numel(results.ok), numel(results.T), toc, options.save_file);

%% (1) sizes
num_T = numel(conditions.T_equilibrium);
expected = [num_T defects.num_cs 5 3];
report_check('size of equilibrium.cs = [num_T num_cs num_pO2 num_Sn] (mismatches)', sum(size(results.equilibrium.cs) ~= expected), 0);
report_check('size of fullquench.groups = [num_T 3 num_pO2 num_Sn] (mismatches)', sum(size(results.fullquench.groups) ~= [num_T 3 5 3]), 0);
report_check('all points solved (failures)', sum(~results.ok(:)), 0);

%% (2) one point against a direct solve: pO2 = 1e-4 atm, Sn = 1e18
direct_conditions = KROGER_Ga2O3_set_pO2(conditions, defects, 1e-4);
direct_conditions.fixed_conc_values(iSn) = 1e18;
direct = defect_equilibrium_dark(direct_conditions, defects);
from_loop = results.equilibrium.defects(:, :, 3, 3);
report_check('loop point (pO2 = 1e-4, Sn = 1e18) vs direct solve: max rel. diff', max(max(abs(from_loop - direct.defects)./max(direct.defects, 1e-300))), 1e-10);

%% (3) Sn totals
Sn_totals = squeeze(results.equilibrium.elements(:, iSn, :, :));
targets = repmat(reshape([1e16 1e17 1e18], 1, 1, 3), [num_T 5 1]);
report_check('Sn total at every point and T: max rel. error', max(abs(Sn_totals(:)./targets(:) - 1)), 1e-8);

%% (4) extraction and export
curve = KROGER_loop_extract(results, 'equilibrium', 'groups', 'V_Ga', 2, [1 1 2]);
fprintf('V_Ga at %g K, Sn = %g cm^-3 vs pO2: %s\n', curve.fixed_values{1}, curve.fixed_values{2}, mat2str(curve.data', 4));
surface = KROGER_loop_extract(results, 'equilibrium', 'groups', 'V_Ga', [2 1], [1 1 2]);
report_check('surface size [num_pO2 num_T] (mismatches)', sum(size(surface.data) ~= [5 num_T]), 0);
report_check('curve = surface column at T(1): max |diff|', max(abs(curve.data - surface.data(:, 1))), 0);
text_file = fullfile(tempdir, 'KROGER_loop_VGa_vs_pO2.txt');
KROGER_loop_export(curve, text_file);
text_lines = strsplit(fileread(text_file), sprintf('\n'));
data_lines = text_lines(~cellfun(@isempty, regexp(text_lines, '^\s*[0-9eE.+-]')));
back = zeros(numel(data_lines), 2);
for line_index = 1:numel(data_lines)
    back(line_index, :) = sscanf(data_lines{line_index}, '%f')';
end
report_check('ASCII export read back: max rel. diff', max(abs(back(:, 2) - curve.data)./curve.data), 1e-7);
mat_file = fullfile(tempdir, 'KROGER_loop_VGa_vs_pO2_T.mat');
KROGER_loop_export(surface, mat_file);
saved = load(mat_file);
report_check('.mat export read back: max |diff|', max(abs(saved.extracted.data(:) - surface.data(:))), 0);
fprintf('\nOpen the results with:  KROGER_loop_viewer(''%s'')\n', options.save_file);

