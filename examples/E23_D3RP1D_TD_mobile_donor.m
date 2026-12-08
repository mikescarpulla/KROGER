%% E23_D3RP1D_TD_mobile_donor.m
% The E22 wafer under an applied bias (KROGER.D3RP1D_TD, "KROGER.D3RP1D-TD").
% The made-up AB semiconductor of E22 (p-type: 1e16 cm^-3 fixed acceptors,
% 0.9e16 cm^-3 interstitial donors with mobility 10 cm2/Vs; left contact
% pinned at midgap = a Schottky contact for holes, blocking for the donors;
% right contact ohmic, holding the donors at 0.9e16 cm^-3).  The wafer is
% first equilibrated with KROGER.D3RP1D (as in E22); every run here starts
% from that state.  V is the potential of the left contact relative to the
% right one, so V < 0 is forward bias for this p-type Schottky diode; J > 0
% flows from the left contact through the wafer to the right one.
% 1) cyclic J-V sweeps 0 -> +1 V -> -1.2 V -> 0 at 1, 1e3 and 1e6 V/s, and at
%    1 V/s with the donors frozen in place (conditions.frozen_species_names)
%    and without site exclusion.  In forward bias the hole current drifts the
%    donors to the blocking left contact; at the slow rate they pile up there
%    until the interstitial sites fill (site exclusion caps M_i at 5e22
%    cm^-3; without it the pile-up exceeds the number of sites), and the
%    positive ionic layer limits the hole current.  Faster sweeps leave the
%    ions behind (hysteresis).
% 2) a voltage step 0 -> +1 V (reverse): the displacement spike, the ionic
%    current that empties a wider layer, and the decay to the reverse
%    saturation current.
% Checks: total current continuous across the wafer (every step of every
% run), J = 0 at zero bias, the donors reach Boltzmann equilibrium in the
% reverse-bias steady state (no ionic current), the donor total changes only
% by the flux through the right contact, ideality 1 of the frozen-ion
% forward current, the site cap.
% Set make_plots = true for the figures.

clear
clc
make_plots = false;
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
conditions.t_out = logspace(-12, 5, 18);
evalc('equilibrium = KROGER.D3RP1D(conditions, defects, rxns);');
kT = conditions.kB*conditions.T_anneal;
q = conditions.q;
names = equilibrium.names;
i_e = find(strcmp(names, 'e^{-}'));
i_h = find(strcmp(names, 'h^{+}'));
i_donor = find(strcmp(names, 'M_{i}^{+1}'));
i_donor_neutral = find(strcmp(names, 'M_{i}^{0}'));
family_donor = find(strcmp(equilibrium.fam_names, 'M_{i}'));
sites = parameters.interstitial_site_density_cm3;
fprintf('equilibrated wafer: V = %+.1e V after %.0e s\n', equilibrium.vR(end), equilibrium.t(end));

%% 1) cyclic sweeps
V_turns = [1.0, -1.2];
labels = {'1 V/s', '1e3 V/s', '1e6 V/s', '1 V/s, frozen donors', '1 V/s, no site exclusion'};
rates = [1, 1e3, 1e6, 1, 1];
frozen = [false, false, false, true, false];
exclusion = [true, true, true, true, false];
sweeps = cell(1, numel(labels));
for k = 1:numel(labels)
    runConditions = conditions;
    if frozen(k)
        runConditions.frozen_species_names = {'M_{i}^{+1}', 'M_{i}^{0}'};
    end
    if ~exclusion(k)
        runConditions.site_exclusion_site_types = [];
    end
    [times, voltages] = D3RP_bias_table_cyclic_sweep(0, V_turns, rates(k));
    runConditions.bias_times_s = times;
    runConditions.bias_voltages_V = voltages;
    runConditions.t_out = unique([linspace(0, times(end), 41), times(2:end)]);
    runConditions.t_out = runConditions.t_out(2:end);
    t0 = tic;
    evalc('result = KROGER.D3RP1D_TD(runConditions, defects, rxns, equilibrium);');
    sweeps{k} = result;
    donorMax = 0;
    for kp = 1:numel(result.prof)
        donorMax = max(donorMax, max(result.prof(kp).Cfam(:, family_donor)));
    end
    fprintf('sweep %-26s: %4d steps, %4.1f s, largest M_i %.2e cm^-3\n', labels{k}, result.nsteps, toc(t0), donorMax);
end

%% 2) voltage step to reverse bias
stepConditions = conditions;
[stepConditions.bias_times_s, stepConditions.bias_voltages_V] = D3RP_bias_table_steps(1e-6, 1.0);
stepConditions.t_out = [1e-6, 1e-6 + logspace(-12, 2, 29)];
evalc('step = KROGER.D3RP1D_TD(stepConditions, defects, rxns, equilibrium);');
fprintf('step 0 -> +1 V: %d steps\n', step.nsteps);

fprintf('\n(a) current continuity and zero bias\n');
for k = 1:numel(labels)
    report_check(sprintf('continuity error of the total current, sweep %s', labels{k}), max(sweeps{k}.currents.continuity_error), 1e-8);
end
report_check('continuity error of the total current, step 0 -> +1 V', max(step.currents.continuity_error), 1e-8);
lastBeforeStep = find(step.currents.t <= 1e-6, 1, 'last');
report_check('|J| at V = 0 at the end of the 1 us hold (A/cm2)', abs(step.currents.J_total(lastBeforeStep)), 1e-12);

fprintf('\n(b) reverse-bias steady state (step, last output): donors in Boltzmann equilibrium\n');
P = step.prof(end);
donor = P.C(:, i_donor);
occupied = P.Cfam(:, family_donor)/sites;
eta = log(max(donor, 1e-300)) - log(1 - occupied) + P.psi/kT;
present = donor > 1e8;
report_check('spread of ln c + gamma + q psi/kBT of M_i^+ (c > 1e8 cm^-3)', max(eta(present)) - min(eta(present)), 1e-5);
fprintf('  reverse current at +1 V: %.3e A/cm2 (holes %.3e, electrons %.3e)\n', step.currents.J_total(end), step.currents.J_species_left(end, i_h), step.currents.J_species_left(end, i_e));

fprintf('\n(c) donor balance: change of the M_i content = -integral of the M_i flux through the right contact\n');
for k = 2:3
    result = sweeps{k};
    currents = result.currents;
    t = [0; currents.t];
    donorRight = [0; currents.flux_right(:, i_donor) + currents.flux_right(:, i_donor_neutral)];
    leaving = sum(currents.transferred_right(end, [i_donor, i_donor_neutral]));
    change = result.areal_fam(family_donor, end) - result.areal_fam(family_donor, 1);
    scale = trapz(t, abs(donorRight));
    report_check(sprintf('|change + leaving| / integral of |flux| (%s)', labels{k}), abs(change + leaving)/max(scale, 1e-300), 1e-6);
end

fprintf('\n(d) forward current with frozen donors: ideality n = (1/kT) dV/d ln|J|\n');
frozenCurrents = sweeps{4}.currents;
[~, kTurn] = max(frozenCurrents.V_applied);
forward = (frozenCurrents.t > frozenCurrents.t(kTurn)) & (frozenCurrents.V_applied < -0.15) & (frozenCurrents.V_applied > -0.35);
fit = polyfit(-frozenCurrents.V_applied(forward), log(abs(frozenCurrents.J_total(forward))), 1);
ideality = 1/(kT*fit(1));
report_check('|n - 1| between -0.15 and -0.35 V', abs(ideality - 1), 0.1);
fprintf('  n = %.3f\n', ideality);

fprintf('\n(e) site exclusion: donors at the blocking contact in forward bias (1 V/s)\n');
slow = sweeps{1};
donorMax = 0;
for kp = 1:numel(slow.prof)
    donorMax = max(donorMax, max(slow.prof(kp).Cfam(:, family_donor)));
end
unlimited = 0;
for kp = 1:numel(sweeps{5}.prof)
    unlimited = max(unlimited, max(sweeps{5}.prof(kp).Cfam(:, family_donor)));
end
report_check('largest M_i / interstitial site density <= 1', donorMax/sites, 1);
report_check('the cap is active: 1 - largest M_i / site density < 0.5', 1 - donorMax/sites, 0.5);
fprintf('  largest M_i = %.2e cm^-3 = %.0f%% of the interstitial sites (without site exclusion: %.2e cm^-3 = %.0f%%)\n', donorMax, 100*donorMax/sites, unlimited, 100*unlimited/sites);
for k = 1:numel(labels)
    currents = sweeps{k}.currents;
    [~, kV] = min(abs(currents.V_applied + 1.2));
    fprintf('  J at -1.2 V, %-26s: %+.3e A/cm2\n', labels{k}, currents.J_total(kV));
end

if make_plots
    figure
    subplot(1, 3, 1)
    for k = 1:numel(labels)
        semilogy(sweeps{k}.currents.V_applied, abs(sweeps{k}.currents.J_total), 'DisplayName', labels{k})
        hold on
    end
    xlabel('V (left vs right contact, V)')
    ylabel('|J| (A/cm^2)')
    title('cyclic J-V sweeps')
    legend show
    subplot(1, 3, 2)
    [turnTimes, ~] = D3RP_bias_table_cyclic_sweep(0, V_turns, 1);
    shownTimes = [0, turnTimes(2), 0.5*(turnTimes(2) + turnTimes(3)), turnTimes(3), slow.t(end)];
    for tShown = shownTimes
        [~, kp] = min(abs(slow.t - tShown));
        loglog(slow.prof(kp).x_um + 1e-4, max(slow.prof(kp).Cfam(:, family_donor), 1), 'DisplayName', sprintf('V = %+.2f V', slow.V_applied(kp)))
        hold on
    end
    loglog([1e-4 10], [sites sites], 'k:', 'DisplayName', 'interstitial sites')
    xlabel('x + 1e-4 (um)')
    ylabel('M_i (cm^{-3})')
    title('donors during the 1 V/s sweep')
    legend show
    subplot(1, 3, 3)
    after = step.currents.t > 1e-6;
    tAfter = step.currents.t(after) - 1e-6;
    loglog(tAfter, abs(step.currents.J_displacement_left(after)), 'DisplayName', 'displacement (left face)')
    hold on
    loglog(tAfter, abs(step.currents.J_species_left(after, i_h)), 'DisplayName', 'holes (left face)')
    loglog(tAfter, abs(step.currents.J_total(after)), 'k--', 'DisplayName', 'total')
    xlabel('t after the step (s)')
    ylabel('|J| (A/cm^2)')
    title('step 0 -> +1 V')
    legend show
end
