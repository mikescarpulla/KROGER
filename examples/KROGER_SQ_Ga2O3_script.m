%% KROGER_SQ_Ga2O3_script.m
% Kinetic sequential quenching (0D) of a beta-Ga2O3 wafer cooled from the
% anneal temperature, with local reactions only (core/+KROGER/DK.m):
% capture/emission, complexes, Frenkel pairs, and diffusion of every mobile
% chargestate to the wafer surfaces as a sink reaction with sink strength
% pi^2/L^2.  Uses the defect and reaction databases of KROGER.D3RP1D.
%
% Mike Scarpulla group / KROGER, November 2026

clear all
clc

addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))

%% constants, databases and material conditions (shared with KROGER.D3RP1D: D3RP_Ga2O3_setup.m)
[conditions, defects, rxns] = D3RP_Ga2O3_setup();

%% temperature history: piecewise linear (s, K)
conditions.SQ_time = [0 1000];
conditions.SQ_T = [1273.15 400];
conditions.SQ_t_out = linspace(0, 1000, 101);

%% ambient: element chemical potentials vs T (O2 at 1 atm, D3RP_Ga2O3_ambient_mu); Sn cannot leave
conditions.SQ_mu_T = linspace(400, 1300, 46)';
conditions.SQ_mu = ambient_mu_table(conditions.SQ_mu_T, 1, conditions, defects);

%% sinks: both faces of a 650 um wafer (k2 = pi^2/L^2)
conditions.SQ_slab_thickness = 0.065;
conditions.SQ_k2_extra = 0;        % e.g. dislocations: ~ rho_dislocation (cm^-2)
conditions.DK_verbose = 0;

%% run
sol = KROGER.SQ(conditions, defects, rxns, []);
fprintf('kinetic SQ: %d steps (%d rejected)\n', sol.nsteps, sol.nrejected);

%% families: start, end, and equilibrium at the final temperature
m_end = kinetic_network(defects, conditions, sol.T(end), rxns);
for f = 1:numel(sol.fam_names)
    Ceq = sum(sol.c_equilibrium(m_end.fam_members{f}, end));
    if max(sol.Cfam(f, :)) > 1e13
        fprintf('  %-28s start %.3e  end %.3e  (equilibrium at %.0f K: %.3e)\n', sol.fam_names{f}, sol.Cfam(f, 1), sol.Cfam(f, end), sol.T(end), Ceq);
    end
end

%% plot
figure(1)
clf
big = find(max(sol.Cfam, [], 2) > 1e13);
semilogy(sol.T, sol.Cfam(big, :), 'LineWidth', 1.5)
hold on
set(gca, 'XDir', 'reverse')
xlabel('T (K)')
ylabel('family total (cm^{-3})')
legend(sol.fam_names(big), 'Location', 'eastoutside')
title('Kinetic SQ, 650 um wafer, 1273 K \rightarrow 400 K in 1000 s')

save('KROGER_SQ_Ga2O3_result.mat', 'sol', 'conditions', 'defects', 'rxns');
