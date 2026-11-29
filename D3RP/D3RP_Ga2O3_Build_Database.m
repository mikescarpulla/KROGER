%% D3RP_Ga2O3_Build_Database.m
% Builds the defect database used by the KROGER.D3RP1D (drift-diffusion-reaction)
% simulation from a KROGER defect database, and saves it in KROGER format
% (a .mat file holding the struct 'defects', newer KROGER field names plus
% aliases) with the extra per-chargestate fields KROGER.D3RP1D needs:
%   cs_Do   diffusion prefactor (cm2/s), one per chargestate
%   cs_Emigration  migration energy (eV), one per chargestate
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
% Diffusion defaults (D0, Em) are also starting values; see the README for
% their sources.
%
% Mike Scarpulla group / D3RP, November 2026

clear all
clc

%% source database and output file
src_db_fname = 'Ga2O3_Varley_all_defects_new_092724.mat';
out_db_fname = 'Ga2O3_D3RP_defects_11262026.mat';
notHere = exist(src_db_fname, 'file') ~= 2;
if notHere
    src_db_fname = fullfile('..', 'Ga2O3', src_db_fname);   % default location inside the KROGER repository
end
src = defects_db_load(src_db_fname);

%% parameters for placeholders
Ec0 = 5.0;                     % CBM on KROGER's absolute scale (Eg0 with EcT_fraction = 0)
Ed_Sn = 0.05;                  % Sn_Ga donor ionization energy (eV) - placeholder

%% default diffusion parameters (per chargestate; same for all q here)
D0_def = 1e-3;     % cm2/s, ~ a^2*nu0/6 with a ~ 3 A, nu0 ~ 1e13 s-1
Em_VGa = 1.0;      % Frodason et al. PRB 107, 024109 (2023): 0.97 eV for V_Ga^3- along [001] (2.08 eV along [100],[010])
Em_Gai = 0.8;      % Frodason et al. (2023): 0.72-1.02 eV for Ga_i^3+ depending on direction
Em_VO = 2.0;       % placeholder; Kyrtsos et al. PRB 95, 245202 (2017): V_O barriers ~1 eV above V_Ga on average
Em_Oi = 1.0;       % placeholder
% Sn moves only as part of a V_Ga-Sn_Ga pair: isolated Sn_Ga is immobile and
% the V_Ga-Sn_Ga complexes diffuse, forming from and dissociating into
% V_Ga + Sn_Ga by reaction (Frodason et al., APL Mater. 11, 041121 (2023);
% Rock et al., APL Mater. 12, 081101 (2024)).  Treating the pair as the
% mobile species includes the correlation of the Sn and vacancy jumps.
D0_VGaSn = 0.2;    % cm2/s, Frodason et al. (2023): fit to SIMS profiles, 1050-1250 C in O2
Em_VGaSn = 3.0;    % eV, same fit (3.0 +/- 0.4 eV; NEB barriers of the complex 3.15-3.42 eV)

qVGa = [1 0 -1 -2 -3];
db = defects_db_new(src);

%% unrelaxed Ga vacancies
o = struct('D0', D0_def, 'Em', Em_VGa, 'note', 'unrelaxed Ga vacancy');
db = defects_db_add_defect(db, src, 'V_{Ga1}', 'V_{GaI}', qVGa, o);
db = defects_db_add_defect(db, src, 'V_{Ga2}', 'V_{GaII}', qVGa, o);

%% split (relaxed) Ga vacancies from the Varley database - a Ga next to the
%% vacancy moves to the ib or ic interstitial site (two Ga1 sites) or to the
%% ia site (between a Ga1 and a Ga2 site)
o = struct('D0', D0_def, 'Em', Em_VGa, 'relax_parent', 'V_{Ga1}');
o.note = 'split vacancy, Varley database';
db = defects_db_add_defect(db, src, 'V_{Ga1,ib}', 'V_{GaI,ib}', qVGa, o);
db = defects_db_add_defect(db, src, 'V_{Ga1,ic}', 'V_{GaI,ic}', qVGa, o);
o.relax_parent = 'V_{Ga2}';
db = defects_db_add_defect(db, src, 'V_{Ga2,ia}', 'V_{GaII,ia}', qVGa, o);

%% O vacancies on the three O sites
o = struct('D0', D0_def, 'Em', Em_VO, 'note', 'O vacancy, Varley database');
db = defects_db_add_defect(db, src, 'V_{O1}', 'V_{OI}', [2 1 0], o);
db = defects_db_add_defect(db, src, 'V_{O2}', 'V_{OII}', [2 1 0], o);
db = defects_db_add_defect(db, src, 'V_{O3}', 'V_{OIII}', [2 1 0], o);

%% Ga interstitial (3+ only)
o = struct('D0', D0_def, 'Em', Em_Gai, 'note', 'Ga interstitial 3+ only');
db = defects_db_add_defect(db, src, 'Ga_{i}', 'Ga_{i}', 3, o);

%% O interstitial (Varley database chargestates 0, -1, -2)
o = struct('D0', D0_def, 'Em', Em_Oi, 'note', 'O interstitial, Varley database');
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
o.constituents = {'V_{Ga2}', 'Sn_{Ga}'};
o.note = 'Varley database; mobile pair, D from Frodason et al. APL Mater. 11, 041121 (2023)';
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
