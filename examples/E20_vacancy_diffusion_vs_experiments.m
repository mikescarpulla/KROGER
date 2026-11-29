%% E20_vacancy_diffusion_vs_experiments.m
% Ga-vacancy and V_Ga-Sn_Ga diffusion in Sn-doped beta-Ga2O3 against the
% experiments the defect database is calibrated to (experiments are
% weighted above computed diffusivities):
%   (a) V_Ga-Sn_Ga pairs normal to (001): Frodason et al., APL Mater. 11,
%       041121 (2023), SIMS on a (001) substrate, D = 0.2*exp(-3.0 eV/kBT)
%   (b) the vacancy diffusivity along [010] that Rock et al., APL Mater. 12,
%       081101 (2024) measured with (Al,Ga)2O3/Ga2O3 superlattices on Sn-doped
%       (010) wafers in 1 atm O2 (linear reaction-diffusion model): 4e-13,
%       4e-13, 1.3e-12 cm^2/s at 1000, 1050, 1100 C.  In the model the
%       vacancies exchange quickly between the free and the Sn-paired
%       states, so the measured D is the KROGER-weighted mean
%         D_eff = sum(D_depth*c)/sum(c) over the V_Ga-containing species,
%       at Sn = 4e18 cm^-3 (3.5-5e18 nominal) in equilibrium with 1 atm O2
%   (c) the b-axis prefactor of the free V_Ga tensor in the database is the
%       weighted fit of (b): Rock's values with a factor-2 uncertainty,
%       Lee, Varley, Scarpulla and Ertekin's computed b/c prefactor ratio
%       (2.84) as a prior with a factor-100 uncertainty, Lee's b - c
%       activation energy (0.99 eV) kept
%   (d) free V_Ga normal to (001) stay at least 1000 times faster than the
%       vacancies Rock measured (Rock et al., from Frodason's free V_Ga)

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
[conditions, defects, rxns] = D3RP_Ga2O3_setup();
iGa = find(strcmp(defects.element_names, 'Ga'));
iO = find(strcmp(defects.element_names, 'O'));
iSn = find(strcmp(defects.element_names, 'Sn'));
Sn_total = 4e18;
T_list = [1273.15 1323.15 1373.15];
D_Rock = [4e-13 4e-13 1.3e-12];
prefactor_b_Lee = 2.84;
uncertainty_experiment = log(2);
uncertainty_Lee = log(100);

%% KROGER equilibrium at Rock's conditions: free and paired V_Ga, D along [010]
conditions_010 = conditions;
conditions_010.depth_direction = '[010]';
conditions_001 = conditions;
conditions_001.depth_direction = '(001)';
n_T = numel(T_list);
fraction_free = zeros(1, n_T);
D_paired_010 = zeros(1, n_T);
D_free_010 = zeros(1, n_T);
D_pair_001 = zeros(1, n_T);
D_free_001 = zeros(1, n_T);
fprintf('Sn %.1e cm^-3, 1 atm O2: V_Ga-containing species in KROGER equilibrium\n', Sn_total);
for k = 1:n_T
    T = T_list(k);
    model = kinetic_network(defects, conditions_010, T, rxns);
    model_001 = kinetic_network(defects, conditions_001, T, rxns);
    [mu_Ga, mu_O] = D3RP_Ga2O3_chem_potentials(T, conditions.ambient_left, conditions);
    mu = -Inf(1, defects.num_elements);
    mu(iGa) = mu_Ga;
    mu(iO) = mu_O;
    mu(iSn) = NaN;
    equilibrium = kinetic_equilibrium(model, conditions_010, T, mu, iSn, Sn_total);
    c = equilibrium.c(:);
    hasVacancy = false(model.Ns, 1);
    isFree = false(model.Ns, 1);
    for f = 1:numel(model.fam_names)
        name = model.fam_names{f};
        isVacancyFamily = ~isempty(strfind(name, 'V_{Ga'));
        if isVacancyFamily
            hasVacancy(model.fam_members{f}) = true;
            isFree(model.fam_members{f}) = isempty(strfind(name, '-'));
        end
    end
    c_vacancy = sum(c(hasVacancy));
    fraction_free(k) = sum(c(isFree))/c_vacancy;
    % D-weighted contribution of everything but the free V_Ga, along [010]
    isBound = hasVacancy & ~isFree;
    D_paired_010(k) = sum(model.D_depth(isBound).*c(isBound))/c_vacancy;
    D_free_010(k) = sum(model.D_depth(isFree).*c(isFree))/sum(c(isFree));
    k_pair = find(strcmp(model.names, 'V_{Ga2}-Sn_{Ga}^{-2}'));
    D_pair_001(k) = model_001.D_depth(k_pair);
    D_free_001(k) = sum(model_001.D_depth(isFree).*c(isFree))/sum(c(isFree));
    fprintf('  %.0f K: V_Ga total %.2e, free fraction %.3f; D along [010]: free %.2e, pair %.2e cm^2/s\n', T, c_vacancy, fraction_free(k), D_free_010(k), model.D_depth(k_pair));
end
D_effective_010 = fraction_free.*D_free_010 + D_paired_010;

%% (a) pairs normal to (001)
kT = conditions.kB*T_list;
D_Frodason = 0.2*exp(-3.0./kT);
fprintf('\n(a) V_Ga-Sn_Ga normal to (001): database / Frodason fit = %s\n', mat2str(D_pair_001./D_Frodason, 4));
report_check('max |ln(D_pair(001)/D_Frodason)|', max(abs(log(D_pair_001./D_Frodason))), 1e-12);

%% (b) vacancy diffusivity along [010]
fprintf('\n(b) effective vacancy D along [010] (cm^2/s): model %s, Rock %s\n', mat2str(D_effective_010, 3), mat2str(D_Rock, 3));
fprintf('    ratio model/Rock %s; pairs alone %s\n', mat2str(D_effective_010./D_Rock, 3), mat2str(D_paired_010./D_Rock, 3));
report_check('max |log10(D_eff/D_Rock)| (factor 2 = 0.30)', max(abs(log10(D_effective_010./D_Rock))), log10(2));

%% (c) the weighted fit of the b-axis prefactor of free V_Ga
k_free = find(strcmp(defects.cs_names, 'V_{Ga2}^{-3}'));
prefactor_b_database = defects.cs_D_axes_prefactor(k_free, 2);
% D_free along b is proportional to the b prefactor (the reference axis is c)
mismatch = @(x) sum(log((fraction_free.*D_free_010*exp(x)/prefactor_b_database + D_paired_010)./D_Rock).^2)/uncertainty_experiment^2 + (x - log(prefactor_b_Lee))^2/uncertainty_Lee^2;
x_fit = fminbnd(mismatch, log(1e-6), log(10), optimset('TolX', 1e-8));
prefactor_b_fit = exp(x_fit);
fprintf('\n(c) b-axis prefactor of free V_Ga (relative to c): fit %.4f, database %.4f, Lee %.2f\n', prefactor_b_fit, prefactor_b_database, prefactor_b_Lee);
fprintf('    free V_Ga [010]/(001) at %.0f K: %.2e (Lee: %.2e)\n', T_list(1), D_free_010(1)/D_free_001(1), D_free_010(1)/D_free_001(1)*prefactor_b_Lee/prefactor_b_database);
report_check('|prefactor_fit/prefactor_database - 1|', abs(prefactor_b_fit/prefactor_b_database - 1), 0.05);

%% (d) free V_Ga normal to (001) against Rock's vacancies
fprintf('\n(d) free V_Ga normal to (001) / Rock''s [010] vacancy D: %s\n', mat2str(D_free_001./D_Rock, 3));
report_check('1e3*D_Rock/D_free(001), at most 1 (free V_Ga >= 1000 times faster)', 1e3/min(D_free_001./D_Rock), 1);
