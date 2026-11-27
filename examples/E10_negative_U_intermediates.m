%% E10_negative_U_intermediates.m
% Negative-U centers (V_Te, Te_Cd in CdTe) have a chargestate that is never
% the ground state, so a database lists only q and q+2.  Capture and
% emission of carriers go one charge at a time, so the kinetic network
% needs the metastable middle state.  defects_db_insert_intermediates adds
% it with E = (E_q + E_q+2)/2 - U/2 (U < 0) and electronic degeneracy 2.
% Checks:
%   (1) the inserted chargestates and energies
%   (2) equilibrium hardly changes (the intermediates are sparse)
%   (3) on cooling (Cd-rich, 1173 -> 673 K in 500 s, no sinks within reach)
%       the V_Te chargestates follow their quasi-equilibrium only when
%       the intermediate exists: without it V_Te^{2+} <-> V_Te^{0} needs a
%       two-carrier step that the reaction generator does not make.

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))
[conditions, d0, r0] = CdTe_kinetic_setup(false);
[~, d1, r1] = CdTe_kinetic_setup(true);
conditions.kSQ_mu_T = 300;
conditions.kSQ_mu = [-0.9 0];             % Te-rich ambient [mu_Cd mu_Te] (placeholder)
fprintf('(1) inserted chargestates (U = -0.3 eV)\n');
new = setdiff(d1.cs_names, d0.cs_names);
for k = 1:numel(new)
    j = find(strcmp(d1.cs_names, new{k}));
    fprintf('    %-16s q = %+d, E_form(EF = 0) = %.3f eV\n', new{k}, d1.cs_q(j), d1.cs_Eform(j));
end
fprintf('    reactions: %d without, %d with intermediates\n', r0.num_rxns, r1.num_rxns);
report_check('two chargestates inserted (|count - 2|)', abs(numel(new) - 2), 0);

fprintf('\n(2) equilibrium, Te-rich ambient\n');
T_list = [600 900 1173];
for k = 1:numel(T_list)
    T = T_list(k);
    m0 = kinetic_network(d0, conditions, T, r0);
    m1 = kinetic_network(d1, conditions, T, r1);
    e0 = kinetic_equilibrium(m0, conditions, T, conditions.kSQ_mu, zeros(1, 0), zeros(1, 0));
    e1 = kinetic_equilibrium(m1, conditions, T, conditions.kSQ_mu, zeros(1, 0), zeros(1, 0));
    worst = 0;
    for f = 1:numel(m0.fam_names)
        C0 = sum(e0.c(m0.fam_members{f}));
        C1 = sum(e1.c(m1.fam_members{f}));
        worst = max(worst, abs(C1/C0 - 1));
    end
    fprintf('    T = %4d K: EF %.4f / %.4f eV, largest change of a family total %.1f %%\n', T, e0.EF, e1.EF, 100*worst);
    report_check(sprintf('|dEF| at %d K (eV)', T), abs(e1.EF - e0.EF), 2e-3);
end

fprintf('\n(3) cooling 1173 -> 673 K in 500 s, Cd-rich\n');
label = {'without intermediates', 'with intermediates'};
dd = {d0, d1};
rr = {r0, r1};
dev = zeros(1, 2);
for ic = 1:2
    c = conditions;
    c.kSQ_mu = [0 -0.9];
    c.kSQ_time = [0 500];
    c.kSQ_T = [1173 673];
    c.kSQ_slab_thickness = 0.2;
    c.kSQ_t_out = [0 500];
    s = kinetic_SQ(c, dd{ic}, rr{ic}, []);
    m = kinetic_network(dd{ic}, c, 673, rr{ic});
    fq = kinetic_fullquench(m, c, 673, s.Cfam(:, end));
    f = find(strcmp(m.fam_names, 'V_{Te}'));
    mem = m.fam_members{f};
    big = fq.c(mem) > 1e-6*sum(fq.c(mem));
    dev(ic) = max(abs(s.c(mem(big), end)./fq.c(mem(big)) - 1));
    fprintf('    %s: EF %.3f eV (quasi-equilibrium %.3f)\n', label{ic}, s.EF(end), fq.EF);
    for j = mem(:)'
        fprintf('       %-14s %.3e (quasi-equilibrium %.3e)\n', m.names{j}, s.c(j, end), fq.c(j));
    end
end
report_check('with intermediates: max |c/c_quasi-eq - 1| of V_Te states', dev(2), 1e-3);
fprintf('    (without intermediates the largest deviation is %.0f %%)\n', 100*dev(1));
