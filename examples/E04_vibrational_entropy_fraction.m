%% E04_vibrational_entropy_fraction.m
% conditions.vibent_f_S scales the 'Quantum' vibrational entropy term:
% 0 = none, 1 = the full quantum formula (default).  Checks:
%   f_S = 1 is identical to leaving the field out,
%   f_S = 0 is identical to vib_ent_flag = 'Off',
%   the vibrational term is linear in f_S (f_S = 0.5 gives exactly half),
%   EF changes smoothly with f_S.  EF need not lie between its f_S = 0 and
%   f_S = 1 values: the vibrational entropy favours interstitials and
%   disfavours vacancies, which pull EF in opposite directions (with the
%   Ga2O3 band edges of Arnab et al. EF at 1500 K has a shallow minimum near
%   f_S = 0.45).

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'Ga2O3'))
[conditions, defects] = KROGER_Ga2O3_default_conditions([1500 1000]);
a = KROGER.EQ(conditions, defects);
fa = KROGER.FQ(a, conditions, defects);
c = conditions;
c.vibent_f_S = 1;
b = KROGER.EQ(c, defects);
fb = KROGER.FQ(b, c, defects);
report_check('f_S = 1 vs no field: max |dc|/c (equilibrium)', max(abs(b.cs(:) - a.cs(:))./max(a.cs(:), 1e-300)), 0);
report_check('f_S = 1 vs no field: max |dc|/c (full quench)', max(abs(fb.cs(:) - fa.cs(:))./max(fa.cs(:), 1e-300)), 0);
c0 = conditions;
c0.vibent_f_S = 0;
z = KROGER.EQ(c0, defects);
fz = KROGER.FQ(z, c0, defects);
co = conditions;
co.vib_ent_flag = 'Off';
o = KROGER.EQ(co, defects);
fo = KROGER.FQ(o, co, defects);
report_check('f_S = 0 vs Off: max |dc|/c (equilibrium)', max(abs(z.cs(:) - o.cs(:))./max(o.cs(:), 1e-300)), 1e-12);
report_check('f_S = 0 vs Off: max |dc|/c (full quench)', max(abs(fz.cs(:) - fo.cs(:))./max(fo.cs(:), 1e-300)), 1e-12);
%% f_S scales the vibrational term linearly
T_check = conditions.T_equilibrium(1);
kBT_check = conditions.kB*T_check;
ch = conditions;
ch.vibent_f_S = 0.5;
TdS_full = defect_vibrational_TdS(defects, conditions, kBT_check, T_check);
TdS_half = defect_vibrational_TdS(defects, ch, kBT_check, T_check);
report_check('max |T*dS_vib(f_S = 0.5) - 0.5*T*dS_vib(f_S = 1)| (eV)', max(abs(TdS_half - 0.5*TdS_full)), 1e-14);

%% EF along f_S = 0, 0.1, ..., 1: smooth, with the end points above
f_S_list = 0:0.1:1;
EF_list = zeros(numel(f_S_list), numel(conditions.T_equilibrium));
for k = 1:numel(f_S_list)
    ch.vibent_f_S = f_S_list(k);
    r = KROGER.EQ(ch, defects);
    EF_list(k, :) = r.EFn(:)';
end
fprintf('\nEF (eV) at %s K:\n', mat2str(conditions.T_equilibrium));
for k = 1:numel(f_S_list)
    fprintf('  f_S = %.1f  %s\n', f_S_list(k), mat2str(EF_list(k, :), 5));
end
report_check('EF at f_S = 0 and 1 vs the solves above: max |dEF| (eV)', max(abs([EF_list(1, :) - z.EFn(:)', EF_list(end, :) - a.EFn(:)'])), 1e-10);
report_check('largest EF change between neighbouring f_S (eV)', max(max(abs(diff(EF_list, 1, 1)))), 0.05);
