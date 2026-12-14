%% Ag_TID_sim_v10_run.m
% Runs version 10 of the Ag_TID_sim problem (Ag_TID_sim_v10_problem.json):
% Ag_TID_sim_v8 with velocity saturation, contact velocities derived from
% thermionic emission, tunneling fed back into the solver and a series
% resistance (Ag_TID_sim_v10_make_problem.m).  Edit the JSON file to change
% the problem; pyKROGER runs the same file
% (problems/ag_tid_sim/ag_tid_sim_v10_run.py).  Saves each stage as
% Ag_TID_sim_v10_stage<k>.mat and prints the carriers left in the diode, the
% tunneling current coupled in the solver against the post-processed one, the
% contact field and the voltage across the diode after the strike.
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

problem_file = fullfile(here, 'Ag_TID_sim_v10_problem.json');
[results, stage_conditions, defects, rxns] = D3RP_problem_run(problem_file, '', fullfile(here, 'Ag_TID_sim_v10'));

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

% the solver's tunneling current at the output times (electrons from the metal > 0)
leakage = strike.schottky_leakage;
step_times = strike.currents.t(:);
fprintf('\n%12s %14s %14s %12s %12s\n', 't - 1 s (s)', 'coupled A/cm2', 'post A/cm2', 'field MV/cm', 'V_device V');
for k = 1:5:numel(leakage.t)
    [~, j] = min(abs(step_times - leakage.t(k)));
    coupled = -strike.currents.J_tunneling(j);
    fprintf('%12.3e %14.4e %14.4e %12.3f %12.3f\n', leakage.t(k), coupled, leakage.J_tunnel(k), leakage.field_V_cm(k)/1e6, strike.currents.V_device(j));
end
