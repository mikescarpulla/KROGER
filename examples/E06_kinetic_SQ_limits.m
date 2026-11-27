%% E06_kinetic_SQ_limits.m
% Kinetic "SQ" (kinetic_SQ): a homogeneous crystal at distance L/2 from
% sinks (free surfaces) cools along a T(t) profile; diffusion to the sinks
% is a reaction with the ambient reservoir at rate D*k^2, k^2 = pi^2/L^2.
% Two limits are checked in beta-Ga2O3 (D3RP database):
%   (A) no sinks (L = Inf) and only carrier reactions: every defect
%       family total is conserved and the end state is KROGER's full
%       quench of the starting totals at the final temperature;
%   (B) dense sinks (L = 10 nm), 1273 -> 1000 K in 1000 s: the crystal
%       follows the full equilibrium with the ambient.

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
[conditions, defects, rxns] = D3RP_Ga2O3_setup();
conditions.kSQ_mu_T = linspace(400, 1300, 46)';
conditions.kSQ_mu = ambient_mu_table(conditions.kSQ_mu_T, 1, conditions, defects);   % O2 at 1 atm, Sn conserved

%% (A)
rA = rxns;
keep = ismember(rA.rxn_category, {'SRH_e', 'SRH_h', 'band_to_band', 'self_trapping', 'polaron_recombination'});
rA.open_rxns = rA.open_rxns(:) & keep(:);
cA = conditions;
cA.kSQ_time = [0 1000];
cA.kSQ_T = [1273.15 700];
cA.kSQ_t_out = linspace(0, 1000, 11);
cA.kSQ_slab_thickness = Inf;
tic;
s = kinetic_SQ(cA, defects, rA, []);
fprintf('(A) no sinks, carrier reactions only: %.1f s, %d steps, %d rejected\n', toc, s.nsteps, s.nrejected);
m = kinetic_network(defects, cA, 700, rA);
fq = kinetic_fullquench(m, cA, 700, s.Cfam(:, 1));
big = fq.c > 1e5;
report_check('family totals conserved: max rel. change', max(max(abs(s.Cfam(:, end) - s.Cfam(:, 1))./max(s.Cfam(:, 1), 1))), 1e-10);
report_check('end state vs full quench at 700 K: max rel. diff (c > 1e5)', max(abs(s.c(big, end) - fq.c(big))./fq.c(big)), 1e-4);
report_check('|EF - EF(full quench)| (eV)', abs(s.EF(end) - fq.EF), 1e-5);

%% (B)
cB = conditions;
cB.kSQ_time = [0 1000];
cB.kSQ_T = [1273.15 1000];
cB.kSQ_t_out = [0 1 10 100 1000];
cB.kSQ_slab_thickness = 1e-6;
tic;
s = kinetic_SQ(cB, defects, rxns, []);
fprintf('\n(B) L = 10 nm: %.1f s, %d steps, %d rejected\n', toc, s.nsteps, s.nrejected);
m = kinetic_network(defects, cB, 1000, rxns);
report_check('|EF - EF(equilibrium)| at 1000 K (eV)', abs(s.EF(end) - s.EF_equilibrium(end)), 1e-3);
big = s.c_equilibrium(:, end) > 1e8;
d = abs(log(s.c(:, end)./s.c_equilibrium(:, end)));
d(~big) = 0;
fam_ok = true(numel(m.fam_names), 1);
for f = 1:numel(m.fam_names)
    fam_ok(f) = max(d(m.fam_members{f})) < 0.05;
end
fprintf('    families within 5 %% of equilibrium: %d of %d (with c > 1e8 cm^-3)\n', sum(fam_ok), numel(fam_ok));
bad = find(~fam_ok);
for k = bad(:)'
    mem = m.fam_members{k};
    fprintf('    not equilibrated: %-24s total %.3e (equilibrium %.3e), D of its members %s cm^2/s\n', m.fam_names{k}, sum(s.c(mem, end)), sum(s.c_equilibrium(mem, end)), mat2str(unique(m.D(mem))', 3));
end
mobile = false(m.Ns, 1);
for f = 1:numel(m.fam_names)
    mem = m.fam_members{f};
    mobile(mem) = any(m.D(mem) > 0);
end
report_check('mobile species: max |ln(c/c_eq)| (c_eq > 1e8)', max(d(mobile)), 0.05);
