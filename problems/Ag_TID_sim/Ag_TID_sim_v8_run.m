%% Ag_TID_sim_v8_run.m
% Runs version 8 of the Ag_TID_sim problem (Ag_TID_sim_v8_problem.json, made
% by Ag_TID_sim_v8_make_problem.m; edit the JSON file to change the problem)
% with KROGER.D3RP1D-TD and saves each stage as Ag_TID_sim_v8_stage<k>.mat
% (D3RP_sol, conditions, defects, rxns, problem).  Open a stage in the
% results viewer:
%   D3RP_results_viewer('Ag_TID_sim_v8_stage2.mat')
% (stage 2: the response to the ion strike; its times are from the strike).
% Python twin: pyKROGER_v2.0/problems/ag_tid_sim/ag_tid_sim_v8_run.py

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

problem_file = fullfile(here, 'Ag_TID_sim_v8_problem.json');
[results, stage_conditions, defects, rxns] = D3RP_problem_run(problem_file, '', fullfile(here, 'Ag_TID_sim_v8'));

%% summary: carriers left in the diode after the strike (per cm2)
strike = results{2};
names = strike.names;
e_index = find(strcmp(names, 'e^{-}'));
h_index = find(strcmp(names, 'h^{+}'));
sth_index = find(strcmp(names, 'STH_{1}^{+1}'));
fprintf('\n%12s %12s %12s %12s\n', 't - 1 s (s)', 'e- (cm^-2)', 'h+ (cm^-2)', 'STH1 (cm^-2)');
for k = 1:10:numel(strike.t)
    P = strike.prof(k);
    x_cm = P.x_um*1e-4;
    areal = trapz(x_cm, P.C);
    fprintf('%12.3e %12.3e %12.3e %12.3e\n', strike.t(k), areal(e_index), areal(h_index), areal(sth_index));
end

%% Schottky reverse leakage after the strike (thermionic + WKB tunneling)
leakage = strike.schottky_leakage;
[peak_A_cm2, peak_index] = max(leakage.J .* (leakage.t >= 30));
fprintf('\nReverse leakage before the strike %.3e A/cm2; peak %.3e A/cm2 at %.1f min after the strike\n', results{1}.schottky_leakage.J(end), peak_A_cm2, leakage.t(peak_index)/60);
