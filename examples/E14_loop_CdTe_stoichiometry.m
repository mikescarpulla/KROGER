%% E14_loop_CdTe_stoichiometry.m
% KROGER_loop_calculation on CdTe (Intuon native defects): equilibrium at
% 1173 and 1073 K swept over the composition x = [Te]/([Te] + [Cd]) around
% 1/2, with the composition fixed by the fixed-composition Newton solver
% (KROGER_CdTe_set_stoichiometry).  Checks:
%   (1) every point solves and holds its target composition (the constraint
%       is exact, KROGER_CdTe_set_stoichiometry, so the error is the solver's
%       relative tolerance on the totals at any width of the sweep)
%   (2) the Te-excess side has more Cd vacancies and the Cd-excess side more
%       Te vacancies, and the Fermi level is lower on the Te-excess side
%   (3) the Te-rich ambient point (the starting mu) is inside the sweep:
%       its x falls between the sweep ends

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))

%% the complete problem and the loop variable
[conditions, defects] = KROGER_CdTe_default_conditions([1173 1073]);
loop_variables(1).name = 'x_Te';
loop_variables(1).units = '[Te]/([Te]+[Cd])';
loop_variables(1).values = 0.5 + linspace(-0.2e-4, 2e-4, 23);
loop_variables(1).apply = @KROGER_CdTe_set_stoichiometry;
options.fullquench_flag = 'On';
options.save_file = fullfile(tempdir, 'KROGER_loop_CdTe_stoichiometry.mat');
options.quiet_flag = 'On';
tic;
results = KROGER_loop_calculation(conditions, defects, loop_variables, options);
fprintf('%d compositions x %d temperatures in %.1f s\n', numel(results.ok), numel(results.T), toc);

%% (1) solved, and the composition of every point
report_check('all points solved (failures)', sum(~results.ok(:)), 0);
names = results.item_names.elements;
iCd = find(strcmp(names, 'Cd'));
iTe = find(strcmp(names, 'Te'));
Cd_total = squeeze(results.equilibrium.elements(:, iCd, :));
Te_total = squeeze(results.equilibrium.elements(:, iTe, :));
x_result = Te_total./(Te_total + Cd_total);
x_target = repmat(loop_variables(1).values, numel(results.T), 1);
report_check('max |x - x_target|', max(abs(x_result(:) - x_target(:))), 1e-12);

%% (2) trends
V_Cd = KROGER_loop_extract(results, 'equilibrium', 'defects', 'V_{Cd}', 2, [1 1]);
V_Te = KROGER_loop_extract(results, 'equilibrium', 'defects', 'V_{Te}', 2, [1 1]);
EF = KROGER_loop_extract(results, 'equilibrium', 'carriers', 'EF', 2, [1 1]);
fprintf('at %g K: x - 1/2 = %s\n  V_Cd %s\n  V_Te %s\n  EF   %s\n', results.T(1), mat2str(loop_variables(1).values - 0.5, 3), mat2str(V_Cd.data', 3), mat2str(V_Te.data', 3), mat2str(EF.data', 4));
report_check('V_Cd rises with x (1 = no)', double(~all(diff(V_Cd.data) > 0)), 0);
report_check('V_Te falls with x (1 = no)', double(~all(diff(V_Te.data) < 0)), 0);
report_check('EF lower on the Te-excess end than on the Cd-excess end (1 = no)', double(EF.data(end) >= EF.data(1)), 0);

%% (3) the Te-rich point
reference = KROGER.EQ(conditions, defects);
x_Te_rich = reference.element_totals(:, iTe)./(reference.element_totals(:, iTe) + reference.element_totals(:, iCd));
fprintf('Te-rich ambient: x - 1/2 = %s\n', mat2str(x_Te_rich' - 0.5, 4));
inside = all(x_Te_rich > loop_variables(1).values(1) & x_Te_rich < loop_variables(1).values(end));
report_check('Te-rich composition inside the sweep (1 = no)', double(~inside), 0);
fprintf('\nOpen the results with:  KROGER_loop_viewer(''%s'')\n', options.save_file);
