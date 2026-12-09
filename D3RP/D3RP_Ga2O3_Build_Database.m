%% D3RP_Ga2O3_Build_Database.m
% Builds the defect database used by the KROGER.D3RP1D (drift-diffusion-reaction)
% simulation from a KROGER defect database, and saves it in KROGER format
% (a .mat file holding the struct 'defects', newer KROGER field names plus
% aliases) with the extra per-chargestate fields KROGER.D3RP1D needs:
%   cs_Do   diffusion prefactor (cm2/s), one per chargestate
%   cs_Emigration  migration energy (eV), one per chargestate; with cs_Do
%              they give D along cs_D_reference_direction
%   cs_D_reference_direction, cs_D_axes_prefactor, cs_D_axes_Eact
%              shape of the (anisotropic) diffusion tensor in the crystal
%              frame e1 = a*, e2 = b, e3 = c (core/diffusion_coefficients.m)
%   cs_diffusion_mediator_name  mediator of the chargestate's diffusion
%              ('' = none; used only with mediated_diffusion_flag = 'On')
%   cs_is_placeholder  true where a value was invented (see notes below)
% and defect-level fields:
%   defect_is_complex, defect_constituents {A,B}  (complex = A + B)
%   defect_relax_parent   (this defect is a relaxed configuration of a parent)
% Reaction properties (SRH cross sections, relaxation barriers, capture
% radii) are not stored here: they are in the rxns database built by
% D3RP_Ga2O3_Build_Reactions.m.
%
% Formation energies follow the KROGER convention
%   dG = cs_Eform + q*EF - dm*mu - dG_vib(T)
% with EF on KROGER's absolute scale (0 = VBM at 0 K).
%
% PLACEHOLDERS (cs_is_placeholder = true) - replace when better data exist:
%   Sn_{Ga}^{0}: shallow donor level Ec0 - Ed_Sn (the database has only +1).
% The diffusion parameters and their sources are listed below and in
% README_D3RP.md (V_O: computed barriers only, no measurement).
%
% Mike Scarpulla group / D3RP, November 2026; diffusion and reaction
% parameters checked against the literature December 2026 (sources below
% and in README_D3RP.md)

clear all
clc

%% source database and output file
src_db_fname = 'Ga2O3_Varley_all_defects_new_092724.mat';
out_db_fname = 'Ga2O3_D3RP_defects_12082026.mat';
notHere = exist(src_db_fname, 'file') ~= 2;
if notHere
    src_db_fname = fullfile('..', 'Ga2O3', src_db_fname);   % default location inside the KROGER repository
end
src = defects_db_load(src_db_fname);

%% parameters for placeholders
% CBM at 0 K on KROGER's absolute scale: Eg0 of the material conditions
% (the Sn_Ga^0 level is placed below it)
addpath(fullfile('..', 'core'))
conditions = KROGER_physical_constants();
D3RP_Ga2O3_Set_Material_Conditions
Ec0 = conditions.Eg0;
clear conditions
Ed_Sn = 0.05;                  % Sn_Ga donor ionization energy (eV) - placeholder

%% diffusion parameters (per chargestate), along the reference direction
%% of each defect's tensor: D = D0*exp(-Em/kBT)
% V_Ga, Ga_i along c (their fast axis): isolated-defect diffusivities of
% Lee, Scarpulla and Ertekin, Phys. Rev. Mater. 8, 054603 (2024) (master
% diffusion equations over the split configurations, nu0 = 1e13 s^-1):
% V_Ga^3- 6.61e-10 (600 K) and 1.45e-6 cm2/s (1200 K), effective barrier
% 0.79 eV; Ga_i^3+ 2.43e-8 and 8.89e-6 cm2/s, 0.61 eV.  They carry no
% defect concentration, so they are used as absolute values:
% D0 = D(1200 K)*exp(Em/kB/1200 K).  Nudged-elastic-band barriers of
% Frodason et al., Phys. Rev. B 107, 024109 (2023): V_Ga^3- 0.97 eV along
% [001] (three-split path), 2.08 eV along [100] and [010]; Ga_i^3+ 0.72,
% 0.80 and 1.02 eV along [010], [001] and [100].  Experiment: the dominant
% intrinsic-defect migration barrier is 0.8 +/- 0.1 eV, attributed to V_Ga
% (Azarov et al., Appl. Phys. Lett. 118, 232101 (2021)).
D0_VGa = 3.0e-3;   % cm2/s
Em_VGa = 0.79;     % eV
D0_Gai = 3.2e-3;   % cm2/s
Em_Gai = 0.61;     % eV
% V_O: no measurement of the vacancy itself.  Kyrtsos, Matsubara and
% Bellotti, Phys. Rev. B 95, 245202 (2017) (PBE, nu0 = 1e13 s^-1) give 14
% jumps: V_O^2+ 1.2-2.7 eV (median 1.8), V_O^0 1.7-4.0 eV (median 2.6).  The
% six lowest V_O^2+ jumps (p3, p6, p4, p9, p11, p14) percolate in every
% direction, so long-range V_O^2+ diffusion is limited by 1.6 eV; the same
% six jumps need up to 2.6 eV for V_O^0.  V_O^+ (not computed) takes the
% midpoint.  Isotropic; D0 = a^2*nu0/6 with a ~ 3 A and nu0 = 1e13 s^-1.
D0_VO = 1e-3;            % cm2/s
Em_VO = [1.6 2.1 2.6];   % eV, q = +2, +1, 0
% O_i: D along b (the fast axis) for O_i^0, O_i^-, O_i^2-: McKnight, Lee and
% Ertekin, PRB 112, 024112 (2025), isolated-interstitial (defect)
% diffusivities, which carry no defect concentration: 2.30e-4 (O_i^0) and
% 6.33e-5 cm2/s (O_i^2-) at 1200 K with barriers 0.28 and 0.24 eV, so
% D0 = D(1200 K)*exp(Ea/kB/1200 K).  O_i^- takes the O_i^2- values.  Their
% O_i self-diffusivities along [100] and [-201] bracket the 18O tracer
% activation energies of Uhlendorf et al. (3.2 +/- 0.4 eV along [100],
% Appl. Phys. Lett. 119, 242106 (2021); 5.0 eV along [-201], Phys. Rev.
% Mater. 7, 093402 (2023)); the tracer D rises at low pO2 (Z. Naturforsch.
% B 79, 225 (2024)), where V_O take over.
D0_Oi = [3.45e-3 6.45e-4 6.45e-4];   % cm2/s, q = 0, -1, -2
Em_Oi = [0.28 0.24 0.24];            % eV
% Sn moves only as part of a V_Ga-Sn_Ga pair: isolated Sn_Ga is immobile and
% the V_Ga-Sn_Ga complexes diffuse, forming from and dissociating into
% V_Ga + Sn_Ga by reaction (Frodason et al., APL Mater. 11, 041121 (2023);
% Rock et al., APL Mater. 12, 081101 (2024)).  Treating the pair as the
% mobile species includes the correlation of the Sn and vacancy jumps.
D0_VGaSn = 0.2;    % cm2/s, Frodason et al. (2023): fit to SIMS profiles, 1050-1250 C in O2
Em_VGaSn = 3.0;    % eV, same fit (3.0 +/- 0.4 eV; NEB barriers of the complex 3.42, 3.15 and 3.37 eV along [100], [010] and [001])
% (their reaction-diffusion fit, on (001) substrates, took free V_Ga as slow,
% 0.1 cm2/s and 2.1 eV, and the pair binding as 1.6 eV)

%% anisotropy of diffusion (beta-Ga2O3 is monoclinic, unique axis b)
% The tensors are diagonal in the frame e1 = a*, e2 = b, e3 = c; D_i(T) is
% proportional to P_i*exp(-E_i/kBT) and the scale is set by D0, Em along the
% reference direction.
% The c values set D0 and Em above; the ratios between directions at the
% same T set the shape.  The same ratios are used for every configuration
% and charge state of a defect.  Off-diagonal (a*-c) elements were not
% reported and are left out.
%   V_Ga, Ga_i: Lee, Scarpulla and Ertekin, Phys. Rev. Mater. 8, 054603
%     (2024), isolated-defect diffusivities: V_Ga^3- at 600 K
%     D(a*, b, c) = 6.19e-17, 9.07e-18, 6.61e-10 cm2/s, effective barriers
%     1.76, 1.78, 0.79 eV; Ga_i^3+ 7.42e-12, 2.34e-9, 2.43e-8 cm2/s and
%     1.15, 0.68, 0.61 eV.  Prefactor ratios P_i follow from these.  The
%     reference direction is c.
%   V_Ga along b: experiment weighted above the computed ratio.  Rock et
%     al. (APL Mater. 12, 081101 (2024)) measured the vacancy diffusivity
%     normal to Sn-doped (010) wafers at 1000-1100 C in O2 (4e-13, 4e-13,
%     1.3e-12 cm2/s), close to the V_Ga-Sn_Ga pair D of Frodason et al.
%     With the free and paired V_Ga fractions that KROGER gives for Sn 4e18
%     in 1 atm O2 (25-39 % free), Lee's b/c ratio (P_b = 2.84) makes that
%     effective D 500-750 times too large.  P_b = 0.00146 is the best fit
%     of Rock's three values (uncertainty a factor 2) with Lee's ratio as a
%     prior (uncertainty a factor 100); Lee's E_b - E_c = 0.99 eV is kept for
%     the temperature dependence, which the data do not fix.  Free V_Ga then
%     move along b about as fast as the pairs.  examples/E20 repeats the fit.
axes_prefactor_VGa = [13.2 0.00146 1];
axes_Eact_VGa = [0.97 0.99 0];
axes_prefactor_Gai = [10.5 0.373 1];
axes_Eact_Gai = [0.54 0.07 0];
reference_direction_c = '[001]';
%   O_i: McKnight, Lee and Ertekin, PRB 112, 024112 (2025): barriers along
%     (a*, b, c) 1.17, 0.28, 1.11 eV (O_i^0) and 1.18, 0.24, 1.18 eV
%     (O_i^2-; used for O_i^- too).  Their prefactors are only plotted:
%     equal prefactors are ASSUMED.  Reference direction b (D0_Oi, Em_Oi).
axes_prefactor_Oi = [1 1 1];
axes_Eact_Oi = [0.89 0 0.83; 0.94 0 0.94; 0.94 0 0.94];   % rows: q = 0, -1, -2
reference_direction_b = '[010]';
%   V_Ga-Sn_Ga: isotropic, from the experiments.  Frodason's SIMS fit on a
%     (001) substrate (D0_VGaSn, Em_VGaSn) and Rock's [010] values agree to
%     within 0.5-1.5 times at 1000-1100 C, so the data show no anisotropy.
%     (The NEB barriers of the complex, 3.42 [100], 3.15 [010] and 3.37 eV
%     [001], with equal prefactors would make [010] 7.6 times faster than
%     (001) at 1273 K.)
axes_prefactor_VGaSn = [1 1 1];
axes_Eact_VGaSn = [0 0 0];
reference_direction_VGaSn = '(001)';

qVGa = [1 0 -1 -2 -3];
db = defects_db_new(src);

%% unrelaxed Ga vacancies
o = struct('D0', D0_VGa, 'Em', Em_VGa, 'note', 'unrelaxed Ga vacancy; D: Lee et al. PRMater 8, 054603 (2024)');
o.D_reference_direction = reference_direction_c;
o.D_axes_prefactor = axes_prefactor_VGa;
o.D_axes_Eact = axes_Eact_VGa;
db = defects_db_add_defect(db, src, 'V_{Ga1}', 'V_{GaI}', qVGa, o);
db = defects_db_add_defect(db, src, 'V_{Ga2}', 'V_{GaII}', qVGa, o);

%% split (relaxed) Ga vacancies from the Varley database - a Ga next to the
%% vacancy moves to the ib or ic interstitial site (two Ga1 sites) or to the
%% ia site (between a Ga1 and a Ga2 site)
o = struct('D0', D0_VGa, 'Em', Em_VGa, 'relax_parent', 'V_{Ga1}');
o.note = 'split vacancy, Varley database; D: Lee et al. PRMater 8, 054603 (2024), b axis fit to Rock et al. APL Mater 12, 081101 (2024)';
o.D_reference_direction = reference_direction_c;
o.D_axes_prefactor = axes_prefactor_VGa;
o.D_axes_Eact = axes_Eact_VGa;
db = defects_db_add_defect(db, src, 'V_{Ga1,ib}', 'V_{GaI,ib}', qVGa, o);
db = defects_db_add_defect(db, src, 'V_{Ga1,ic}', 'V_{GaI,ic}', qVGa, o);
o.relax_parent = 'V_{Ga2}';
db = defects_db_add_defect(db, src, 'V_{Ga2,ia}', 'V_{GaII,ia}', qVGa, o);

%% O vacancies on the three O sites
o = struct('D0', D0_VO, 'Em', Em_VO, 'note', 'O vacancy, Varley database; Em: Kyrtsos et al. PRB 95, 245202 (2017)');
db = defects_db_add_defect(db, src, 'V_{O1}', 'V_{OI}', [2 1 0], o);
db = defects_db_add_defect(db, src, 'V_{O2}', 'V_{OII}', [2 1 0], o);
db = defects_db_add_defect(db, src, 'V_{O3}', 'V_{OIII}', [2 1 0], o);

%% Ga interstitial (3+ only)
o = struct('D0', D0_Gai, 'Em', Em_Gai, 'note', 'Ga interstitial 3+ only; D: Lee et al. PRMater 8, 054603 (2024)');
o.D_reference_direction = reference_direction_c;
o.D_axes_prefactor = axes_prefactor_Gai;
o.D_axes_Eact = axes_Eact_Gai;
db = defects_db_add_defect(db, src, 'Ga_{i}', 'Ga_{i}', 3, o);

%% O interstitial (Varley database chargestates 0, -1, -2)
o = struct('D0', D0_Oi, 'Em', Em_Oi, 'note', 'O interstitial, Varley database; D: McKnight et al. PRB 112, 024112 (2025)');
o.D_reference_direction = reference_direction_b;
o.D_axes_prefactor = axes_prefactor_Oi;
o.D_axes_Eact = axes_Eact_Oi;
db = defects_db_add_defect(db, src, 'O_{i}', 'O_{i}', [0 -1 -2], o);

%% Sn donor on the Ga2 (octahedral) site, +1 and 0
k1 = find(strcmp(src.cs_names, 'Sn^{+1}_{GaII}'));
E_Sn_p1 = src.cs_Eform(k1);
E_Sn_0 = E_Sn_p1 + (Ec0 - Ed_Sn);
% immobile: Sn moves only within the V_Ga-Sn_Ga complexes below
o = struct('D0', 0, 'Em', 0, 'ph_q', 0, 'ph_Eform', E_Sn_0, 'degen_elec_q', 0, 'degen_elec_val', 2);
o.note = 'Sn_GaII donor, immobile (moves within V_Ga-Sn_Ga complexes); 0 state PLACEHOLDER (shallow level Ec0-Ed_Sn, spin degeneracy 2)';
% mediated diffusion example (active only with mediated_diffusion_flag = 'On'):
% The alternative, Sn moving by exchange with Ga vacancies on the Ga2 site
% (mediated diffusion, D_Sn proportional to the V_Ga2 site fraction; cs_Do
% is then D at unit vacancy site fraction), neglects the vacancy flux that
% the exchange carries; the mobile complexes above are used instead.
%   o.mediator = 'V_{Ga2}';
%   o.D0 = 1e-1;
%   o.Em = 1.0;
db = defects_db_add_defect(db, src, 'Sn_{Ga}', 'Sn_{GaII}', [1 0], o);

%% complexes, formed by diffusion-limited reaction of their constituents
% V_Ga-Sn_Ga pairs: mobile, the same D for every configuration and charge
% state (Frodason et al. fit one complex, (V_Ga-Sn_Ga)^2-)
o = struct('D0', D0_VGaSn, 'Em', Em_VGaSn, 'is_complex', true);
o.D_reference_direction = reference_direction_VGaSn;
o.D_axes_prefactor = axes_prefactor_VGaSn;
o.D_axes_Eact = axes_Eact_VGaSn;
o.constituents = {'V_{Ga2}', 'Sn_{Ga}'};
o.note = 'Varley database; mobile pair, D from Frodason et al. APL Mater. 11, 041121 (2023), consistent with Rock et al. APL Mater. 12, 081101 (2024)';
db = defects_db_add_defect(db, src, 'V_{Ga2}-Sn_{Ga}', 'V_{GaII}-Sn_{GaII}', [1 0 -1 -2], o);
o.constituents = {'V_{Ga1,ib}', 'Sn_{Ga}'};
db = defects_db_add_defect(db, src, 'V_{Ga1,ib}-Sn_{Ga}', 'V_{GaI,ib}-Sn_{Ga}', [0 -1 -2], o);
o.constituents = {'V_{Ga1,ic}', 'Sn_{Ga}'};
db = defects_db_add_defect(db, src, 'V_{Ga1,ic}-Sn_{Ga}', 'V_{GaI,ic}-Sn_{Ga}', [0 -1 -2], o);
% the other complexes: immobile (no data)
o = struct('D0', 0, 'Em', 0, 'is_complex', true);
o.note = 'Varley database';
o.constituents = {'Sn_{Ga}', 'V_{O3}'};
db = defects_db_add_defect(db, src, 'Sn_{Ga}-V_{O3}', 'Sn_{GaII}-V_{OIII}', [2 1 0 -1], o);
o.constituents = {'V_{Ga1,ib}', 'V_{O1}'};
db = defects_db_add_defect(db, src, 'V_{Ga1,ib}-V_{O1}', 'V_{GaI,ib}-V_{OI}', [2 1 0 -1 -2 -3], o);
o.constituents = {'O_{i}', 'Sn_{Ga}'};
db = defects_db_add_defect(db, src, 'O_{i}-Sn_{Ga}', 'O_{i}-Sn_{GaII}', [0 -1], o);

defects = defects_db_finalize(db);

%% consistency checks: complexes must have the composition of their constituents
for k = 1:defects.num_defects
    isCx = defects.defect_is_complex(k);
    if isCx
        kA = find(strcmp(defects.defect_names, defects.defect_constituents{k, 1}));
        kB = find(strcmp(defects.defect_names, defects.defect_constituents{k, 2}));
        dmAB = defects.cs_dm(defects.cs_indices_lo(k), :);
        dmA = defects.cs_dm(defects.cs_indices_lo(kA), :);
        dmB = defects.cs_dm(defects.cs_indices_lo(kB), :);
        bad = any(dmAB ~= dmA + dmB);
        if bad
            warning('composition of %s is not that of %s + %s', defects.defect_names{k}, defects.defect_names{kA}, defects.defect_names{kB})
        end
    end
end

%% print a summary: chargestates, transition levels, placeholders
fprintf('\n%-28s %4s %10s %s\n', 'chargestate', 'q', 'Eform(eV)', 'source');
for k = 1:defects.num_cs
    flag = '';
    isPh = defects.cs_is_placeholder(k);
    if isPh
        flag = '  <-- PLACEHOLDER';
    end
    fprintf('%-28s %+4d %10.4f %s%s\n', defects.cs_names{k}, defects.cs_q(k), defects.cs_Eform(k), defects.cs_source_names{k}, flag);
end
fprintf('\nTransition levels on the KROGER scale (eV above the 0 K VBM):\n');
for k = 1:defects.num_defects
    idx = defects.cs_indices_lo(k):defects.cs_indices_hi(k);
    for m = 1:numel(idx)-1
        qa = defects.cs_q(idx(m));
        qb = defects.cs_q(idx(m+1));
        lev = (defects.cs_Eform(idx(m+1)) - defects.cs_Eform(idx(m)))/(qa - qb);
        fprintf('  %-22s (%+d/%+d) = %7.3f\n', defects.defect_names{k}, qa, qb, lev);
    end
end

%% save in KROGER format
save(out_db_fname, 'defects', '-v7');
fprintf('\nSaved %d defects / %d chargestates to %s\n', defects.num_defects, defects.num_cs, out_db_fname);
