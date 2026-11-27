%% E04_vibrational_entropy_fraction.m
% conditions.vibent_f_S scales the 'Quantum' vibrational entropy term:
% 0 = none, 1 = the full quantum formula (default).  Checks:
%   f_S = 1 is identical to leaving the field out,
%   f_S = 0 is identical to vib_ent_flag = 'Off',
%   f_S = 0.5 lies in between.

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'Ga2O3'))
[conditions, defects] = KROGER_Ga2O3_default_conditions([1500 1000]);
a = defect_equilibrium_dark(conditions, defects);
fa = defect_fullquench_dark(a, conditions, defects);
c = conditions;
c.vibent_f_S = 1;
b = defect_equilibrium_dark(c, defects);
fb = defect_fullquench_dark(b, c, defects);
report_check('f_S = 1 vs no field: max |dc|/c (equilibrium)', max(abs(b.cs(:) - a.cs(:))./max(a.cs(:), 1e-300)), 0);
report_check('f_S = 1 vs no field: max |dc|/c (full quench)', max(abs(fb.cs(:) - fa.cs(:))./max(fa.cs(:), 1e-300)), 0);
c0 = conditions;
c0.vibent_f_S = 0;
z = defect_equilibrium_dark(c0, defects);
fz = defect_fullquench_dark(z, c0, defects);
co = conditions;
co.vib_ent_flag = 'Off';
o = defect_equilibrium_dark(co, defects);
fo = defect_fullquench_dark(o, co, defects);
report_check('f_S = 0 vs Off: max |dc|/c (equilibrium)', max(abs(z.cs(:) - o.cs(:))./max(o.cs(:), 1e-300)), 1e-12);
report_check('f_S = 0 vs Off: max |dc|/c (full quench)', max(abs(fz.cs(:) - fo.cs(:))./max(fo.cs(:), 1e-300)), 1e-12);
ch = conditions;
ch.vibent_f_S = 0.5;
h = defect_equilibrium_dark(ch, defects);
fprintf('\nEF (eV) at %s K:  f_S = 1: %s   f_S = 0.5: %s   f_S = 0: %s\n', mat2str(conditions.T_equilibrium), mat2str(a.EFn', 4), mat2str(h.EFn', 4), mat2str(z.EFn', 4));
between = all((h.EFn - a.EFn).*(h.EFn - z.EFn) <= 0);
report_check('EF(f_S = 0.5) between EF(0) and EF(1) (1 = no)', double(~between), 0);
