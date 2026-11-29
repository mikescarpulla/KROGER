%% E11_D3RP_long_time_vs_KROGER_equilibrium.m
% A 10 um beta-Ga2O3 wafer (Sn 1e18 cm^-3), cut on (001) (the default
% depth direction of the Ga2O3 setup, with anisotropic diffusion), is
% annealed by KROGER.D3RP1D at 1273 K for 1e7 s, starting from a full quench
% from 2073 K (far from equilibrium at 1273 K).  The wafer centre is then
% compared with KROGER equilibrium solves on the same defect database and
% carriers:
%   (a) the centre has stopped changing;
%   (b) full equilibrium with the ambient (mu_Ga, mu_O of the surfaces,
%       the local Sn total fixed), from kinetic_equilibrium and from
%       KROGER.EQ (Newton, Sn fixed): the families without V_O are close
%       (a few percent).  O vacancies quenched in from 2073 K remain,
%       mostly bound in the immobile V_Ga1,ib-V_O1 complex (~1.6e16 cm^-3,
%       200 times its equilibrium value); they relax on a ~6e14 s time
%       scale, and their charge shifts EF and the other families slightly.
%   (c) local equilibrium at the local composition: KROGER.EQ
%       with the Ga, O and Sn totals of the centre fixed (fixed-composition
%       Newton).  Every species matches, including the complexes and free
%       V_O1, except the families held at their surface value by
%       diffusion: the O interstitials (D = 5.6e-11 cm^2/s normal to (001);
%       they diffuse fast only along b, 1.1e-7 cm^2/s), and V_O2 and
%       V_O3, which no local reaction produces (no complex holds them and
%       no reaction converts V_O1 into them).  The recombination of O
%       interstitials with the V_O released by the complexes is what slowly
%       drains the quenched-in vacancies; the script prints the time scale.

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
addpath(fullfile('..', 'Ga2O3'))
[conditions, defects, rxns] = D3RP_Ga2O3_setup();
conditions.solver.verbose = 0;
conditions.thickness_um = 10;
conditions.mesh_hmax_um = 0.5;
conditions.t_out = logspace(-9, 7, 33);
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
fprintf('\nsteady state: largest change of ln c between t = %.1e and %.1e s\n', sol.t(end-1), sol.t(end));
report_check('max |d ln c| at the wafer centre (c > 1e8 cm^-3)', max(abs(log(c_mid(big)./c_mid0(big)))), 1e-3);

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
% the charged V_Ga1,ib-V_O1 complex, ~1.6e16 cm^-3 at 1e7 s) shift the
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
S = load(fullfile('..', 'D3RP', 'Ga2O3_D3RP_defects_11262026.mat'));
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
% families held at their surface value by diffusion: the O interstitials
% (fast), and the O vacancies on the sites that no local reaction fills
% (no complex holds V_O2 or V_O3, and no reaction converts V_O1 into them);
% local equilibrium, with one mu_O for every O site, does not apply to them
oiFam = ~cellfun(@isempty, strfind(model.fam_names, 'O_{i}'));
heldFam = oiFam(:) | strcmp(model.fam_names(:), 'V_{O2}') | strcmp(model.fam_names(:), 'V_{O3}');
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

%% time scale of the remaining relaxation: O Frenkel recombination
lnm = log(c_mid);
[del, ~] = carrier_degeneracy(lnm(model.icar) - model.lnN(model.icar), model.car_is_band, model.car_degen, conditions);
[~, ~, rate] = kinetic_reaction_rates(model.rx, c_mid, lnm, del);
isFr = strcmp(model.rx.category(:), 'frenkel') & ~cellfun(@isempty, strfind(model.rx.label(:), 'O_{i}'));
net_Fr = sum(rate(isFr));
VO_excess = sum(fam(slowFam, 1) - fam(slowFam, 2));
fprintf('\nnet O Frenkel recombination at the centre %.2e cm^-3/s; O vacancies in excess %.2e cm^-3 -> time scale %.1e s\n', net_Fr, VO_excess, VO_excess/net_Fr);
