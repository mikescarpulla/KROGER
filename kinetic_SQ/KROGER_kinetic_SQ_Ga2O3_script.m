%% KROGER_kinetic_SQ_Ga2O3_script.m
% Kinetic sequential quenching (0D) of a beta-Ga2O3 wafer cooled from the
% anneal temperature, with local reactions only (core/kinetic_SQ.m):
% capture/emission, complexes, Frenkel pairs, and diffusion of every mobile
% chargestate to the wafer surfaces as a sink reaction with sink strength
% pi^2/L^2.  Uses the defect and reaction databases of D3RP.
%
% Mike Scarpulla group / KROGER, November 2026

clear all
clc

addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))

%% physical constants (same as KROGER)
conditions.q = 1.602176565e-19;
conditions.h = 6.62606957e-34;
conditions.kB = 8.6173324e-5;
conditions.mo = 9.1093837e-31;
conditions.eps0 = 8.8541878128e-14;

%% databases and material conditions (shared with D3RP)
defects = defects_db_load(fullfile('..', 'D3RP', 'Ga2O3_D3RP_defects_11262026.mat'));
D3RP_Set_Ga2O3_Material_Conditions
D3RP_Set_Ga2O3_Thermo_Conditions
D3RP_Set_Ga2O3_Kinetic_Conditions
rxns = rxns_load(fullfile('..', 'D3RP', 'Ga2O3_D3RP_rxns_11262026.mat'), defects, conditions);

%% temperature history: piecewise linear (s, K)
conditions.kSQ_time = [0 1000];
conditions.kSQ_T = [1273.15 400];
conditions.kSQ_t_out = linspace(0, 1000, 101);

%% ambient: element chemical potentials vs T (pO2 = 1 atm); Sn cannot leave
Tg = linspace(400, 1300, 46)';
conditions.kSQ_mu_T = Tg;
M = -Inf(numel(Tg), defects.num_elements);
iGa = find(strcmp(defects.element_names, 'Ga'));
iO = find(strcmp(defects.element_names, 'O'));
iSn = find(strcmp(defects.element_names, 'Sn'));
for k = 1:numel(Tg)
    [M(k, iGa), M(k, iO)] = D3RP_chem_potentials(Tg(k), 1, conditions);
end
M(:, iSn) = NaN;
conditions.kSQ_mu = M;

%% sinks: both faces of a 650 um wafer (k2 = pi^2/L^2)
conditions.kSQ_slab_thickness = 0.065;
conditions.kSQ_k2_extra = 0;        % e.g. dislocations: ~ rho_dislocation (cm^-2)
conditions.kSQ_verbose = 0;

%% run
sol = kinetic_SQ(conditions, defects, rxns, []);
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

save('KROGER_kinetic_SQ_Ga2O3_result.mat', 'sol', 'conditions', 'defects', 'rxns');
