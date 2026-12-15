%% Ag_TID_sim_v11_run.m
% Runs version 11 of the Ag_TID_sim problem (Ag_TID_sim_v11_problem.json):
% Ag_TID_sim_v10 with a donor-like electron trap X_{trap} at Ec - 0.80 eV
% (2e15 cm^-3), started from the steady state under the ion beam at -100 V
% (solver 1D.SS), then the beam is switched off at -100 V
% (Ag_TID_sim_v11_make_problem.m).  Edit the JSON file to change the
% problem; pyKROGER runs the same file (problems/ag_tid_sim/ag_tid_sim_v11_run.py).
% Saves each stage as Ag_TID_sim_v11_stage<k>.mat and prints how the steady
% state was found, the occupied traps and the leakage current under the beam
% and after it: the current at the Schottky face of each output profile (the
% mean over the faces, result.currents.J_total, carries the round-off of the
% n+ layer, about 1e-5 A/cm2, so it does not resolve smaller currents).
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

problem_file = fullfile(here, 'Ag_TID_sim_v11_problem.json');
[results, stage_conditions, defects, rxns] = D3RP_problem_run(problem_file, '', fullfile(here, 'Ag_TID_sim_v11'));

beam = results{1};
info = beam.steady_state;
fprintf('\nSteady state under the beam: %s, %d Newton iterations, %d drive steps, largest scaled residual %.1e\n', info.method, info.newton_iterations, info.lambda_steps, info.relative_residual);
occupied = find(strcmp(beam.names, 'X_{trap}^{0}'));
fprintf('\n%12s %14s %12s\n', 't (s)', 'J (A/cm2)', 'X0 (cm^-2)');
labels = {'beam on', 'beam off'};
for s = 1:2
    result = results{s};
    fprintf('%s\n', labels{s});
    for k = 1:numel(result.t)
        if s == 2 && mod(k - 1, 5) ~= 0
            continue
        end
        P = result.prof(k);
        schottky_face = P.J_total(1);
        areal = trapz(P.x_um*1e-4, P.C(:, occupied));
        fprintf('%12.3e %14.4e %12.4e\n', result.t(k), schottky_face, areal);
    end
end
