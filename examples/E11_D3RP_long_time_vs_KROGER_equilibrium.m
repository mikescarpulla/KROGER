%% E11_D3RP_long_time_vs_KROGER_equilibrium.m
% A 10 um beta-Ga2O3 wafer (Sn 1e18 cm^-3) is annealed by D3RP at
% 1273 K for 1e7 s, starting from a full quench from 2073 K (far from
% equilibrium at 1273 K).  The wafer centre is then compared with KROGER
% equilibrium solves on the same defect database and carriers:
%   (a) the centre has stopped changing;
%   (b) full equilibrium with the ambient (mu_Ga, mu_O of the surfaces,
%       the local Sn total fixed), from kinetic_equilibrium and from
%       defect_equilibrium_dark (Newton, Sn fixed): every family matches
%       except the O-vacancy families.  Those hold O vacancies quenched in
%       from 2073 K, mostly bound in the immobile V_Ga1,ib-V_O1 complex,
%       which relax on a 1e10-1e11 s time scale (dissociation of the
%       complex and out-diffusion of the few free V_O).
%   (c) local equilibrium at the local composition: defect_equilibrium_dark
%       with the Ga, O and Sn totals of the centre fixed (fixed-composition
%       Newton).  Every species matches, including the O-vacancy families,
%       except the O interstitials: fast diffusion (D = 1.1e-7 cm^2/s)
%       holds them at the surface value, 200 times above local Frenkel
%       equilibrium with the excess V_O.  Their recombination with the
%       V_O released by the complexes is what slowly drains the quenched-in
%       vacancies; the script prints the resulting time scale.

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
sol = D3RP_run_anneal(conditions, defects, rxns);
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
fprintf('    Ec - EF: D3RP %.6f eV, equilibrium %.6f eV\n', dEF_mid, model.bands.Ec - eqk.EF);
report_check('|Ec - EF| difference (eV)', abs(dEF_mid - (model.bands.Ec - eqk.EF)), 1e-4);
slowFam = ~cellfun(@isempty, strfind(model.fam_names, 'V_{O'));
slow = false(model.Ns, 1);
for f = find(slowFam(:))'
    slow(model.fam_members{f}) = true;
end
fastBig = big & ~slow(:);
report_check('max |ln(c_D3RP/c_eq)|, families without V_O (c > 1e8)', max(abs(log(c_mid(fastBig)./eqk.c(fastBig)))), 1e-2);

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
eqK = defect_equilibrium_dark(kc, kdb);
c_mid_cs = c_mid(model.cs_map(1:kdb.num_cs));
bigK = c_mid_cs > 1e8;
fprintf('\n(b) KROGER defect_equilibrium_dark (Newton, Sn fixed): %d iterations\n', eqK.newton_iterations);
fprintf('    Ec - EF: D3RP %.6f eV, KROGER %.6f eV\n', dEF_mid, model.bands.Ec - eqK.EFn);
report_check('|Ec - EF| difference D3RP vs KROGER (eV)', abs(dEF_mid - (model.bands.Ec - eqK.EFn)), 1e-4);
fastK = bigK & ~slow(model.cs_map(1:kdb.num_cs));
report_check('max |ln(c_D3RP/c_KROGER)|, families without V_O (c > 1e8)', max(abs(log(c_mid_cs(fastK)./eqK.cs(fastK)'))), 1e-2);
report_check('KROGER vs kinetic_equilibrium: max |ln ratio|', max(abs(log(eqk.c(model.cs_map(bigK)) ./ eqK.cs(bigK)'))), 1e-8);

%% (c) local equilibrium at the local Ga, O and Sn content
tot_mid = model.dm'*c_mid;
kl = kc;
kl.fixed_conc_flag([iGa iO iSn]) = 1;
kl.fixed_conc_values = zeros(1, kdb.num_elements);
kl.fixed_conc_values([iGa iO iSn]) = tot_mid([iGa iO iSn]);
kl.num_fixed_elements = 3;
kl.indices_of_fixed_elements = [iGa iO iSn];
eqL = defect_equilibrium_dark(kl, kdb);
fprintf('\n(c) KROGER with the centre Ga, O, Sn defect totals fixed (%.3e, %.3e, %.3e cm^-3): %d Newton iterations\n', tot_mid(iGa), tot_mid(iO), tot_mid(iSn), eqL.newton_iterations);
fprintf('    mu_Ga, mu_O: local %.4f, %.4f eV; ambient %.4f, %.4f eV\n', eqL.mu(iGa), eqL.mu(iO), mu_Ga, mu_O);
report_check('|Ec - EF| difference D3RP vs local equilibrium (eV)', abs(dEF_mid - (model.bands.Ec - eqL.EFn)), 1e-4);
oiFam = ~cellfun(@isempty, strfind(model.fam_names, 'O_{i}'));
oi = false(model.Ns, 1);
for f = find(oiFam(:))'
    oi(model.fam_members{f}) = true;
end
notOi = bigK & ~oi(model.cs_map(1:kdb.num_cs));
report_check('max |ln(c_D3RP/c_local)|, all but O_i families (c > 1e8)', max(abs(log(c_mid_cs(notOi)./eqL.cs(notOi)'))), 1e-2);
isOi = bigK & oi(model.cs_map(1:kdb.num_cs));
fprintf('    O_i families: D3RP / local equilibrium = %s (ambient equilibrium: %s)\n', mat2str((c_mid_cs(isOi)./eqL.cs(isOi)')', 3), mat2str((c_mid_cs(isOi)./eqK.cs(isOi)')', 4));

%% the families at the centre
fprintf('\nlargest families and the O-vacancy families at the centre (cm^-3)\n');
fprintf('  %-26s %11s %11s %11s\n', 'family', 'D3RP', 'ambient eq', 'local eq');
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
