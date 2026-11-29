%% D3RP_Ga2O3_Set_Material_Conditions.m
% Band structure, statistics, dielectric, transport and lattice-site
% parameters for beta-Ga2O3.  Band and site values are those of
% KROGER_Set_Ga2O3_Material_Conditions.m so the energy scale matches the
% KROGER defect database (0 = VBM at 0 K, CBM at Eg0 at 0 K).  The
% formation energies are fixed on that scale except for the vibrational
% entropy; the band edges move with T (Varshni, EcT_fraction of dEg in the
% CB), which moves the charge transition levels relative to the edges.

% vibrational entropy reference (KROGER): x = T0/T for the mean phonon mode
conditions.vibent_T0 = 870;
% conditions.vib_ent_flag = '3kB';
conditions.vib_ent_flag = 'Quantum';
% fraction of the quantum vibrational entropy: 0 = none, 1 = full 'Quantum' formula
conditions.vibent_f_S = 1;
% conditions.vib_ent_flag = 'Off';

% T-independent values (used when T_dep_bands_flag = 'Off')
conditions.TRef = 300;
conditions.EgRef = 4.8;
conditions.EvRef = 0;                  % Ec = EvRef + EgRef
conditions.NcRef = 1e19;
conditions.NvRef = 5e20;

% T-dependent band gap (Varshni) and partition of dEg between CB and VB
conditions.T_dep_bands_flag = 'On';
conditions.Eg0 = 5.1;                  % Arnab et al. (Sturm et al.)
conditions.varshini_a = 0.00105248259206626;
conditions.varshini_b = 676.975385507958;
conditions.EcT_fraction = 0.40;        % fraction of dEg taken by the CB (the VB takes the rest); Arnab et al.: 0.40 +/- 0.05

% carrier statistics: Boltzmann unless the quasi-Fermi level is within
% FD_threshold_kT of a band edge, then Fermi-Dirac (smooth blend of width FD_blend_kT)
% conditions.Boltz_or_FD_flag = 'Boltz';
% conditions.Boltz_or_FD_flag = 'FD';
conditions.Boltz_or_FD_flag = 'Hybrid';
conditions.FD_threshold_kT = 3;
conditions.FD_blend_kT = 1;

% dielectric constant (static; beta-Ga2O3 is anisotropic, ~10-12.4)
conditions.eps_r = 10.0;

% monoclinic lattice (C2/m, unique axis b; Ahman et al., Acta Cryst. C 52,
% 1336 (1996)).  It defines the crystal frame e1 = a*, e2 = b, e3 = c of the
% diffusion tensors in the defect database and converts Miller indices to
% directions (core/crystal_direction_vector.m).
conditions.lattice_constants_A = [12.214 3.0371 5.7981];   % a b c (Angstrom)
conditions.lattice_angles_deg = [90 103.83 90];            % alpha beta gamma

% site densities (cm^-3), same order as KROGER: Ga1 Ga2 O1 O2 O3 ia ib ic i
conditions.num_sites = [1.91e22; 1.91e22; 1.91e22; 1.91e22; 1.91e22; 1.91e22; 1.91e22; 1.91e22; 1.91e22];

%% electronic carriers (shared KROGER description, core/carrier_list.m)
% One entry per carrier, in parallel vectors.  kinds:
%   'band'      3D parabolic band, Fermi-Dirac F_1/2; DOS = N_ratio*Nc (CB)
%               or N_ratio*Nv (VB).  More CB valleys, heavy/light/split-off
%               holes are added as more band entries.
%   'localized' self-trapped carrier (small polaron) on lattice sites,
%               lattice-gas statistics (at most one per site); N = degen *
%               num_sites(site_index)
% carrier_dE = level relative to carrier_band_ref, in electron energy (eV):
%   +E_relax above Ev for a self-trapped hole, -E_relax below Ec for a
%   self-trapped electron, +dE above Ec for a higher CB valley
% The self-trapping barriers are reaction properties (rxns database); the
% detrapping barrier follows by detailed balance as E_trap + E_relax
% (0.1 + 0.4 = 0.5 eV for the default STH).
conditions.carrier_names = {'e^{-}', 'h^{+}', 'STH_{1}^{+1}', 'STH_{2}^{+1}'};
conditions.carrier_kind = {'band', 'band', 'localized', 'localized'};
conditions.carrier_q = [-1 1 1 1];
conditions.carrier_band_ref = {'CB', 'VB', 'VB', 'VB'};
conditions.carrier_dE = [0 0 0.4 0.4];
conditions.carrier_N_ratio = [1 1 NaN NaN];
conditions.carrier_site_index = [NaN NaN 3 4];      % O1, O2 in conditions.num_sites
conditions.carrier_degen = [1 1 1 1];
% transport (KROGER.D3RP1D only)
%   band carriers: thermal-velocity mass (m0) for SRH sigma*vth, mobility
%   mu = mu300*(T/300)^mu_Texp (cm2/Vs), D = mu*kBT/q (Einstein)
%   localized carriers: hopping D = hop_D0*exp(-hop_Em/kBT) (0 = immobile)
conditions.carrier_mstar_th = [0.28 3.0 NaN NaN];   % hole mass placeholder - very flat valence band
conditions.carrier_mu300 = [150 5 NaN NaN];         % hole mobility placeholder
conditions.carrier_mu_Texp = [-1.5 -1.5 NaN NaN];
conditions.carrier_hop_D0 = [NaN NaN 0 0];
conditions.carrier_hop_Em = [NaN NaN 0 0];
% Example additions: a second CB valley 0.3 eV up with 3x the DOS, and a
% self-trapped electron 0.25 eV below Ec on Ga2 sites with spin degeneracy 2:
%   conditions.carrier_names{end+1} = 'e2^{-}';    kind 'band',  q -1, 'CB', dE 0.3,   N_ratio 3
%   conditions.carrier_names{end+1} = 'STE^{-1}';  kind 'localized', q -1, 'CB', dE -0.25, site 2, degen 2
