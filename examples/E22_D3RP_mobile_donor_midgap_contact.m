%% E22_D3RP_mobile_donor_midgap_contact.m
% KROGER.D3RP1D for a made-up binary semiconductor AB (Eg = 2 eV) at 300 K
% with a mobile interstitial donor (D3RP/D3RP_hypothetical_AB_setup.m).
% Defects: shallow acceptor X_B (Ev + 0.05 eV, 1e16 cm^-3, immobile) and
% shallow interstitial donor M_i (Ec - 0.05 eV, 0.9e16 cm^-3, mobility 10
% cm2/Vs), so the 10 um wafer starts p-type (net 1e15 cm^-3).  Electrons
% 500, holes 100 cm2/Vs.  The interstitial sites (5e22 cm^-3) are limited by
% site exclusion, so M_i can never exceed 5e22 cm^-3.
% Surfaces: left (x = 0) Fermi level pinned at midgap for electrons and
% holes, no flux of M_i; right (x = L) ohmic for electrons and holes, M_i
% held at 0.9e16 cm^-3.  The wafer floats (zero total current).
% The midgap pinning depletes the p-type wafer near the left surface; the
% field pushes the positive donors out of the depletion region toward the
% bulk and out through the right contact.  While the ions move, the hole
% current that balances their current must cross the barrier at the left
% surface, so an open-circuit voltage builds up (vR, up to ~0.65 V) and the
% ions leave only as fast as holes can be supplied: the last part of the
% relaxation takes ~1e3 s, not the ~1e-5 s of ionic diffusion.
% Checks:
%   (a) steady state: the profiles stop changing and vR -> 0;
%   (b) the steady state is the thermodynamic equilibrium: an independent
%       Poisson-Boltzmann solve on the same mesh (carriers, X_B chargestates
%       and lattice-gas M_i at the single Fermi level E_ref, M_i in
%       equilibrium with the right contact) gives the same psi and
%       concentrations;
%   (c) X_B (immobile, no flux) is conserved; M_i stays below the
%       interstitial site density.
% Set make_plots = true for the figure.

clear
clc
make_plots = false;
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
fprintf('Hypothetical AB:\n');
disp(parameters)
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
conditions.t_out = logspace(-12, 5, 35);
mu_M = conditions.ambient_right(strcmp(defects.element_names, 'M'));
fprintf('mu_M at the right contact: %.4f eV (holds M_i at %.2e cm^-3)\n', mu_M, parameters.right_donor_concentration_cm3);
result = KROGER.D3RP1D(conditions, defects, rxns);

kT = conditions.kB*conditions.T_anneal;
names = result.names;
i_h = find(strcmp(names, 'h^{+}'));
i_acceptor = find(strcmp(names, 'X_{B}^{-1}'));
i_donor = find(strcmp(names, 'M_{i}^{+1}'));
[~, k_peak] = max(abs(result.vR));
fprintf('\nopen-circuit voltage vR (left contact relative to right): peak %+.3f V at t = %.1e s, %+.2e V at t = %.0e s\n', result.vR(k_peak), result.t(k_peak), result.vR(end), result.t(end));

%% (a) steady state
P = result.prof(end);
P_before = result.prof(end-1);
fprintf('\n(a) steady state\n');
significant = P.C > 1e4;
change = max(abs(log(P.C(significant)./P_before.C(significant))));
report_check(sprintf('max |d ln c| between t = %.1e and %.1e s (c > 1e4)', result.t(end-1), result.t(end)), change, 1e-6);
report_check('|vR| at the end (V)', abs(result.vR(end)), 1e-6);

%% (b) independent Poisson-Boltzmann equilibrium on the final mesh
E_ref = result.E_ref;
Ec = parameters.band_gap_eV;
Ev = 0;
Nc = parameters.Nc_cm3;
Nv = parameters.Nv_cm3;
Eform = defects.cs_Eform(:);
prefactor = defects.cs_tot_prefactor(:);
charge = defects.cs_q(:);
acceptorStates = [find(strcmp(defects.cs_names, 'X_{B}^{0}')), find(strcmp(defects.cs_names, 'X_{B}^{-1}'))];
donorStates = [find(strcmp(defects.cs_names, 'M_{i}^{+1}')), find(strcmp(defects.cs_names, 'M_{i}^{0}'))];
interstitialSites = parameters.interstitial_site_density_cm3;
x = P.x_um'*1e-4;
J = numel(x);
h = diff(x);
volume = zeros(1, J);
volume(1:end-1) = volume(1:end-1) + h/2;
volume(2:end) = volume(2:end) + h/2;
epsilon = conditions.eps_r*conditions.eps0;
e = conditions.q;
psi = linspace(Ev + parameters.left_EF_above_Ev_eV - E_ref, 0, J);
for iteration = 1:100
    [rho, d_rho] = D3RP_hypothetical_AB_equilibrium_charge(psi, E_ref, kT, Ec, Ev, Nc, Nv, Eform, prefactor, charge, acceptorStates, donorStates, mu_M, interstitialSites, parameters.acceptor_total_cm3);
    F = zeros(1, J);
    F(1:end-1) = F(1:end-1) - epsilon*diff(psi)./h;
    F(2:end) = F(2:end) + epsilon*diff(psi)./h;
    F = F - e*volume.*rho;
    diagonal = zeros(1, J);
    diagonal(1:end-1) = diagonal(1:end-1) + epsilon./h;
    diagonal(2:end) = diagonal(2:end) + epsilon./h;
    diagonal = diagonal - e*volume.*d_rho;
    lower = -epsilon./h;
    upper = -epsilon./h;
    F(1) = 0;
    F(end) = 0;
    diagonal(1) = 1;
    diagonal(end) = 1;
    upper(1) = 0;
    lower(end) = 0;
    A = spdiags([[lower, 0]', diagonal', [0, upper]'], [-1 0 1], J, J);
    step = -(A\F')';
    psi = psi + max(min(step, 0.1), -0.1);
    if max(abs(step)) < 1e-12
        break
    end
end
[~, ~, p_eq, acceptor_eq, donor_eq] = D3RP_hypothetical_AB_equilibrium_charge(psi, E_ref, kT, Ec, Ev, Nc, Nv, Eform, prefactor, charge, acceptorStates, donorStates, mu_M, interstitialSites, parameters.acceptor_total_cm3);
fprintf('\n(b) steady state = equilibrium (independent Poisson-Boltzmann solve, %d Newton iterations)\n', iteration);
report_check('max |psi - psi_PB| (V)', max(abs(P.psi' - psi)), 1e-6);
labels = {'holes', 'X_B^-', 'M_i^+'};
columns = [i_h, i_acceptor, i_donor];
references = {p_eq, acceptor_eq, donor_eq};
for k = 1:3
    reference = references{k};
    keep = reference > 1e4;
    computed = P.C(:, columns(k))';
    report_check(sprintf('max relative error of %s (c > 1e4 cm^-3)', labels{k}), max(abs(computed(keep)./reference(keep) - 1)), 1e-4);
end

%% (c) conservation and the site limit
fprintf('\n(c) conservation and site exclusion\n');
thickness = x(end) - x(1);
acceptorRatio = result.areal_fam(1, end)/(parameters.acceptor_total_cm3*thickness);
report_check('X_B areal total / (1e16 cm^-3 * L) - 1', abs(acceptorRatio - 1), 1e-10);
donorMax = 0;
for k = 1:numel(result.prof)
    donorMax = max(donorMax, max(result.prof(k).Cfam(:, 2)));
end
report_check('max M_i over all times / interstitial site density', donorMax/interstitialSites, 1);
donorLoss = 1 - result.areal_fam(2, end)/result.areal_fam(2, 1);
fprintf('  M_i lost through the right contact: %.2f%% of the initial content\n', 100*donorLoss);
leftRegion = P.x_um < 1.0;
xLeft = P.x_um(leftRegion);
donorLeft = P.C(leftRegion, i_donor);
depleted = xLeft(find(donorLeft > 0.5*parameters.donor_total_cm3, 1));
analytic = sqrt(2*epsilon*(parameters.left_EF_above_Ev_eV - (E_ref - Ev) - kT)/(e*parameters.acceptor_total_cm3))*1e4;
fprintf('  donor-free layer: M_i^+ reaches half its bulk value at %.3f um (depletion approximation with only X_B^- charged: %.3f um)\n', depleted, analytic);

if make_plots
    times = [1e-11 1e-9 1e-7 1e-5 1e-2 1e5];
    figure
    for t_show = times
        [~, k] = min(abs(log(result.t(2:end)/t_show)));
        prof = result.prof(k + 1);
        label = sprintf('t = %.0e s', result.t(k + 1));
        subplot(2, 2, 1)
        plot(prof.x_um, prof.EC, 'DisplayName', label)
        hold on
        subplot(2, 2, 2)
        semilogy(prof.x_um, max(prof.C(:, i_donor), 1), 'DisplayName', label)
        hold on
        subplot(2, 2, 3)
        semilogy(prof.x_um, max(prof.C(:, i_h), 1), 'DisplayName', label)
        hold on
    end
    subplot(2, 2, 1)
    xlim([0 2])
    xlabel('x (um)')
    ylabel('E_C (eV)')
    legend show
    subplot(2, 2, 2)
    xlim([0 2])
    ylim([1e10 2e16])
    xlabel('x (um)')
    ylabel('M_i^+ (cm^{-3})')
    subplot(2, 2, 3)
    xlim([0 2])
    xlabel('x (um)')
    ylabel('p (cm^{-3})')
    subplot(2, 2, 4)
    semilogx(result.t(2:end), result.vR(2:end))
    xlabel('t (s)')
    ylabel('vR (V)')
    title('open-circuit voltage')
end

