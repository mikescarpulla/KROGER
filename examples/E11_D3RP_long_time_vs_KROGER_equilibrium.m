%% E11_D3RP_long_time_vs_KROGER_equilibrium.m
% A 10 um beta-Ga2O3 wafer (Sn 1e18 cm^-3), cut on (001) (the default
% depth direction of the Ga2O3 setup, with anisotropic diffusion), is
% annealed by KROGER.D3RP1D at 1273 K in 1 atm O2 for 1e8 s, starting from
% a full quench from equilibrium at 2073 K in 0.02 atm O2.  With the band
% edges of the Ga2O3 setup (Eg0 = 5.1 eV, a fraction 0.40 of dEg(T) in the
% CB, Arnab et al.) V_Ga are suppressed at 2073 K: the wafer starts with
% 1.6e15 cm^-3 V_Ga and n close to [Sn] (Ec - EF = 0.49 eV).  During the
% anneal V_Ga diffuse in from the surfaces (Ga leaves through them) to the
% 1273 K equilibrium, 3.3e17 cm^-3 in all forms, which compensates the Sn
% (Ec - EF = 1.05 eV).  The wafer centre is then compared with KROGER
% equilibrium solves on the same defect database and carriers:
%   (a) the centre has stopped changing, apart from V_O2 and V_O3, which
%       drain slowly to their surface value (neutral V_O migrate over
%       2.6 eV, Kyrtsos et al.; 1e8 s rather than 1e7 s lets them drain
%       enough for (c));
%   (b) full equilibrium with the ambient (mu_Ga, mu_O of the surfaces,
%       the local Sn total fixed), from kinetic_equilibrium and from
%       KROGER.EQ (Newton, Sn fixed): the families without V_O agree to a
%       few 1e-3.  Of the O vacancies quenched in from 2073 K, 2.7e15
%       cm^-3 remain, bound in the immobile V_Ga1,ib-V_O1 complex (37 times
%       its equilibrium value).  O interstitials from the surfaces fill them
%       (O_i + V_Ga1,ib-V_O1 -> V_Ga1,ib), but O_i are scarce (~4e7 cm^-3 in
%       1 atm O2, mostly O_i^2-, which the negative complex repels) and fast
%       only along b, so normal to (001) a healed layer grows from each
%       surface, limited by the O_i supply; the script prints its depth
%       (~2 um at 1e8 s) and when it would reach the centre.
%   (c) local equilibrium at the local composition: KROGER.EQ
%       with the Ga, O and Sn totals of the centre fixed (fixed-composition
%       Newton).  Every species matches, including the complexes, free V_O1
%       and the O interstitials (consumed by the complexes before they reach
%       the centre), except V_O2 and V_O3: they follow the surfaces by
%       diffusion (see (a)), because the scarce O_i are the only local
%       reaction partners that relate them to V_O1.

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
addpath(fullfile('..', 'Ga2O3'))
[conditions, defects, rxns] = D3RP_Ga2O3_setup();
conditions.solver.verbose = 0;
conditions.thickness_um = 10;
conditions.mesh_hmax_um = 0.5;
conditions.t_out = logspace(-9, 8, 35);
T = conditions.T_anneal;

tic;
sol = KROGER.D3RP1D(conditions, defects, rxns);
fprintf('anneal: %d steps, %.0f s\n', sol.nsteps, toc);

%% the centre of the (symmetric) wafer at the last two output times
P = sol.prof(end);
P0 = sol.prof(end-1);
c_mid = P.C(end, :)';
c_mid0 = P0.C(end, :)';
model = kinetic_network(defects, conditions, T, rxns);
big = c_mid > 1e8;
% V_O2 and V_O3: their only local reaction partners are the scarce O
% interstitials, so they follow the surfaces by (slow) diffusion
drainedFam = strcmp(model.fam_names(:), 'V_{O2}') | strcmp(model.fam_names(:), 'V_{O3}');
drained = false(model.Ns, 1);
for f = find(drainedFam)'
    drained(model.fam_members{f}) = true;
end
steady = big & ~drained;
fprintf('\nsteady state: largest change of ln c between t = %.1e and %.1e s\n', sol.t(end-1), sol.t(end));
report_check('max |d ln c| at the wafer centre, all but V_O2, V_O3 (c > 1e8 cm^-3)', max(abs(log(c_mid(steady)./c_mid0(steady)))), 1e-3);
bigDrained = big & drained;
if any(bigDrained)
    fprintf('    V_O2, V_O3 (still draining): max |d ln c| %.3e\n', max(abs(log(c_mid(bigDrained)./c_mid0(bigDrained)))));
end

%% (a) kinetic_equilibrium with the ambient mu and the local Sn content
iGa = find(strcmp(defects.element_names, 'Ga'));
iO = find(strcmp(defects.element_names, 'O'));
iSn = find(strcmp(defects.element_names, 'Sn'));
[mu_Ga, mu_O] = D3RP_Ga2O3_chem_potentials(T, conditions.ambient_left, conditions);
mu = -Inf(1, defects.num_elements);
mu(iGa) = mu_Ga;
mu(iO) = mu_O;
mu(iSn) = NaN;
Sn_mid = model.dm(:, iSn)'*c_mid;
eqk = kinetic_equilibrium(model, conditions, T, mu, iSn, Sn_mid);
dEF_mid = P.EC(end) - P.EFn(end);
fprintf('\n(a) kinetic_equilibrium at the centre (Sn = %.4e cm^-3)\n', Sn_mid);
fprintf('    Ec - EF: KROGER.D3RP1D %.6f eV, equilibrium %.6f eV\n', dEF_mid, model.bands.Ec - eqk.EF);
% the O vacancies quenched in from 2073 K that are still present (mostly in
% the charged V_Ga1,ib-V_O1 complex, ~2.7e15 cm^-3 at 1e8 s) shift the
% charge balance, so the centre is only close to the ambient equilibrium:
% loose tolerances here; the tight comparison is (c)
report_check('|Ec - EF| difference (eV)', abs(dEF_mid - (model.bands.Ec - eqk.EF)), 2e-3);
slowFam = ~cellfun(@isempty, strfind(model.fam_names, 'V_{O'));
slow = false(model.Ns, 1);
for f = find(slowFam(:))'
    slow(model.fam_members{f}) = true;
end
fastBig = big & ~slow(:);
report_check('max |ln(c_D3RP/c_eq)|, families without V_O (c > 1e8)', max(abs(log(c_mid(fastBig)./eqk.c(fastBig)))), 5e-2);

%% (b) the KROGER engine on the same database and carriers
S = load(fullfile('..', 'D3RP', 'Ga2O3_D3RP_defects_12082026.mat'));
kdb = S.defects;
kc = conditions;
kc.T_equilibrium = T;
kc.num_T_equilibrium = 1;
kc.kBT_equilibrium = conditions.kB*T;
kc.T_dep_bands_flag = 'On';
kc.EgT_equilibrium = model.bands.Eg;
kc.EcT_equilibrium = model.bands.Ec;
kc.EvT_equilibrium = model.bands.Ev;
kc.NcT_equilibrium = model.bands.Nc;
kc.NvT_equilibrium = model.bands.Nv;
kc.num_elements = kdb.num_elements;
kc.muT_equilibrium = -30*ones(1, kdb.num_elements);
kc.muT_equilibrium(iGa) = mu_Ga;
kc.muT_equilibrium(iO) = mu_O;
kc.Nd = 0;
kc.Na = 0;
kc.fixed_defects = zeros(kdb.num_defects, 1);
kc.num_fixed_defects = 0;
kc.T_dep_fixed_defect_flag = 'Off';
kc.fixed_defects_concentrations = 0;
kc.fixed_conc_flag = zeros(1, kdb.num_elements);
kc.fixed_conc_flag(iSn) = 1;
kc.fixed_conc_values = zeros(1, kdb.num_elements);
kc.fixed_conc_values(iSn) = Sn_mid;
kc.num_fixed_elements = 1;
kc.indices_of_fixed_elements = iSn;
kc.search_method_flag = 'Newton';
kc.Ef_mu_guesses_supplied_flag = 'Off';
kc.site_blocking_flag = 'Off';
kc.host_element_names = {'Ga', 'O'};
kc.host_element_sites = {[1 2], [3 4 5]};
eqK = KROGER.EQ(kc, kdb);
c_mid_cs = c_mid(model.cs_map(1:kdb.num_cs));
bigK = c_mid_cs > 1e8;
fprintf('\n(b) KROGER KROGER.EQ (Newton, Sn fixed): %d iterations\n', eqK.newton_iterations);
fprintf('    Ec - EF: KROGER.D3RP1D %.6f eV, KROGER.EQ %.6f eV\n', dEF_mid, model.bands.Ec - eqK.EFn);
report_check('|Ec - EF| difference KROGER.D3RP1D vs KROGER.EQ (eV)', abs(dEF_mid - (model.bands.Ec - eqK.EFn)), 2e-3);
fastK = bigK & ~slow(model.cs_map(1:kdb.num_cs));
report_check('max |ln(c_D3RP/c_KROGER)|, families without V_O (c > 1e8)', max(abs(log(c_mid_cs(fastK)./eqK.cs(fastK)'))), 5e-2);
report_check('KROGER vs kinetic_equilibrium: max |ln ratio|', max(abs(log(eqk.c(model.cs_map(bigK)) ./ eqK.cs(bigK)'))), 1e-8);

%% (c) local equilibrium at the local Ga, O and Sn content
tot_mid = model.dm'*c_mid;
kl = kc;
kl.fixed_conc_flag([iGa iO iSn]) = 1;
kl.fixed_conc_values = zeros(1, kdb.num_elements);
kl.fixed_conc_values([iGa iO iSn]) = tot_mid([iGa iO iSn]);
kl.num_fixed_elements = 3;
kl.indices_of_fixed_elements = [iGa iO iSn];
eqL = KROGER.EQ(kl, kdb);
fprintf('\n(c) KROGER with the centre Ga, O, Sn defect totals fixed (%.3e, %.3e, %.3e cm^-3): %d Newton iterations\n', tot_mid(iGa), tot_mid(iO), tot_mid(iSn), eqL.newton_iterations);
fprintf('    mu_Ga, mu_O: local %.4f, %.4f eV; ambient %.4f, %.4f eV\n', eqL.mu(iGa), eqL.mu(iO), mu_Ga, mu_O);
report_check('|Ec - EF| difference KROGER.D3RP1D vs local equilibrium (eV)', abs(dEF_mid - (model.bands.Ec - eqL.EFn)), 1e-4);
% families held by diffusion: V_O2 and V_O3 (see the steady state above),
% whose only local reaction partners are the scarce O interstitials, so
% local equilibrium, with one mu_O for every O site, does not apply to them
% (the O interstitials are left out of the check as well: they are below
% the 1e8 cm^-3 threshold at the centre, where the complexes consume them)
oiFam = ~cellfun(@isempty, strfind(model.fam_names, 'O_{i}'));
heldFam = oiFam(:) | drainedFam;
held = false(model.Ns, 1);
for f = find(heldFam)'
    held(model.fam_members{f}) = true;
end
notHeld = bigK & ~held(model.cs_map(1:kdb.num_cs));
report_check('max |ln(c_D3RP/c_local)|, all but O_i, V_O2, V_O3 (c > 1e8)', max(abs(log(c_mid_cs(notHeld)./eqL.cs(notHeld)'))), 1e-2);
isHeld = bigK & held(model.cs_map(1:kdb.num_cs));
fprintf('    O_i, V_O2, V_O3 chargestates: KROGER.D3RP1D / local equilibrium = %s (/ ambient equilibrium: %s)\n', mat2str((c_mid_cs(isHeld)./eqL.cs(isHeld)')', 3), mat2str((c_mid_cs(isHeld)./eqK.cs(isHeld)')', 4));

%% the families at the centre
fprintf('\nlargest families and the O-vacancy families at the centre (cm^-3)\n');
fprintf('  %-26s %11s %11s %11s\n', 'family', 'D3RP1D', 'ambient eq', 'local eq');
fam = zeros(numel(model.fam_names), 3);
for f = 1:numel(model.fam_names)
    mem = model.fam_members{f};
    fam(f, 1) = sum(c_mid(mem));
    cod = model.code(mem);
    cod = cod(cod > 0);
    fam(f, 2) = sum(eqK.cs(cod));
    fam(f, 3) = sum(eqL.cs(cod));
end
[~, ord] = sort(fam(:, 1), 'descend');
show = unique([ord(1:6); find((slowFam(:) | oiFam(:)) & fam(:, 1) > 1e8)], 'stable');
for k = show(:)'
    fprintf('  %-26s %11.4e %11.4e %11.4e\n', model.fam_names{k}, fam(k, 1), fam(k, 2), fam(k, 3));
end

%% time scale of the remaining relaxation: O Frenkel recombination, free
%% (O_i + V_O) and inside complexes (O_i + V_Ga-V_O, O_i + Sn_Ga-V_O,
%% V_O + O_i-Sn_Ga); each removes one O vacancy
lnm = log(c_mid);
[del, ~] = carrier_degeneracy(lnm(model.icar) - model.lnN(model.icar), model.car_is_band, model.car_degen, conditions);
[~, ~, rate] = kinetic_reaction_rates(model.rx, c_mid, lnm, del);
isFrenkelCategory = strcmp(model.rx.category(:), 'frenkel') | strcmp(model.rx.category(:), 'complex_frenkel');
isFr = isFrenkelCategory & ~cellfun(@isempty, strfind(model.rx.label(:), 'O_{i}'));
net_Fr = sum(rate(isFr));
VO_excess = sum(fam(slowFam, 1) - fam(slowFam, 2));
fprintf('\nnet O Frenkel recombination (free and in complexes) at the centre %.2e cm^-3/s; O vacancies in excess %.2e cm^-3\n', net_Fr, VO_excess);

%% the O vacancies are drained from the surfaces: the O_i that diffuse in
%% fill the V_O of the complexes as fast as they arrive, so a front moves in
%% (parabolically: it is limited by the O_i supply D*c at the surface)
complexFam = strcmp(model.fam_names(:), 'V_{Ga1,ib}-V_{O1}');
complexMembers = model.fam_members{find(complexFam, 1)};
complex_profile = sum(P.C(:, complexMembers), 2);
x_um = P.x_um(:);
iHalf = find(complex_profile > 0.5*complex_profile(end), 1);
x_front = x_um(iHalf);
x_centre = x_um(end);
fprintf('V_Ga1,ib-V_O1 healed (below half its centre value) to %.3f um from the surface at %.1e s;\n', x_front, sol.t(end));
fprintf('a parabolic front reaches the centre (%.2f um) after about %.1e s\n', x_centre, sol.t(end)*(x_centre/x_front)^2);
