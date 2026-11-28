function params = CdTe_dbt_params()
% Optical (trap <-> band) problem of CdTe for the dbt package (dbt_*.m), in
% the params format of dbt_new_script.m: physical constants, material, bands,
% a reference trap and the light.  KROGER.DK uses it for illumination
% (DK_light_rates): it sets T and the carriers itself, and each optical
% transition (conditions.DK_optical_transitions) places its own trap level
% and can replace any trap field.  The values are the CdTe-like placeholders
% of dbt_new_script.m; the band gap (Varshni 1.606 eV, 4e-4 eV/K, 160 K)
% matches CdTe_kinetic_setup.  The light: a Gaussian of 1e17 photons cm^-2
% s^-1 at 1.0 eV (below the gap: trap photoionization only); change
% params.light for other sources.

%% physical constants
params.q = 1.602176634e-19;
params.h_J = 6.62607015e-34;
params.hbar_J = params.h_J/(2*pi);
params.h_eV = params.h_J/params.q;
params.hbar_eV = params.hbar_J/params.q;
params.kB_J = 1.380649e-23;
params.kB_eV = params.kB_J/params.q;
params.c = 2.99792458e8;
params.c_cms = params.c*100;
params.eps0 = 8.8541878128e-12;
params.m0 = 9.1093837015e-31;
params.Ry_H = 13.605693122994;
params.T = 300;
params.kBT_eV = params.T*params.kB_eV;

%% material
params.material.eps_s = 10.4;
params.material.nr = 2.9;

%% bands
params.bands.Eg_0K = 1.606;
params.bands.gapModel = 'varshni';
params.bands.aV = 4.0e-4;
params.bands.bV = 160;
params.bands.Sg = 2.0;
params.bands.hw_ph = 0.015;
params.bands.xv = 0.3;
params.bands.massModel = 'kane';
params.bands.mc = 0.09;
params.bands.mv = 0.70;
params.bands.EP = 20.0;
params.bands.Dso = 0.90;
params.bands.Mc = 1;
params.bands.Ry_c = params.Ry_H*params.bands.mc/params.material.eps_s^2;
params.bands.Ry_v = params.Ry_H*params.bands.mv/params.material.eps_s^2;
params.bands.bgr_on = false;
params.bands.bgr_Cc = [];
params.bands.bgr_Cv = [];
params.bands.bgr_tol = 1e-8;
params.bands.bgr_maxiter = 300;

%% carriers (KROGER.DK sets n, p and the mode; EF0 is only a reference)
params.carriers.vth_n_300 = 1e7;
params.carriers.vth_p_300 = 1e7;
params.carriers.vth_n = params.carriers.vth_n_300;
params.carriers.vth_p = params.carriers.vth_p_300;
params.carriers.EF0 = 0.75;
params.carriers.EFn0 = params.carriers.EF0;
params.carriers.EFp0 = params.carriers.EF0;
params.carriers.nonEQ_mode = 'densities';
params.carriers.n = 1;
params.carriers.p = 1;
params.carriers.EFn = [];
params.carriers.EFp = [];

%% reference trap (each optical transition sets its level)
params.trap.NT = 1e16;
params.trap.ET0 = 0.90;
params.trap.xT = 0.3;
params.trap.g = 1;
params.trap.wv = 0.7;
params.trap.wc = 1 - params.trap.wv;
params.trap.envelope = 'auto';
params.trap.a_v_nm = 0.5;
params.trap.a_c_nm = 0.5;
params.trap.S = 5;
params.trap.hw0 = 0.020;
params.trap.Z_TC = 0;
params.trap.Z_VT = 0;
params.trap.nonrad_captureModel = 'constant';
params.trap.sig_n = 1e-15;
params.trap.sig_p = 1e-15;
params.trap.nsig = 8;
params.trap.trim = 1e-14;
params.trap.gammaFWHM = 0.020;
params.trap.keepChannels = false;
params.trap.maxChannelElements = 2e6;

%% light
params.light.int_BB_flag = false;
params.light.Phi_ext_type = 'gaussian';
params.light.gauss_tot_flux = 1e17;
params.light.gauss_center = 1.00;
params.light.gauss_fwhm = 0.05;
params.light.uni_density = 1e18;
params.light.uni_Elo = 0.2;
params.light.uni_Ehi = 1.0;
params.light.extBB_tot_flux = 1e18;
params.light.extBB_T = 5800;
params.light.extBB_kBT = params.light.extBB_T*params.kB_eV;
params.light.custom = [];

%% numerics
params.light.Eph_eV = [];
params.light.Emin = [];
params.light.Emax = [];
params.light.dE = [];
params.light.maxPoints = 20000;

%% band-to-band (dbt_rates)
params.b2b.on = true;
end
