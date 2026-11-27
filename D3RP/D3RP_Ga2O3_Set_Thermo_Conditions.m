%% D3RP_Ga2O3_Set_Thermo_Conditions.m
% Anneal temperature, ambient at each face, and the initial state.

% isothermal anneal temperature (K)
conditions.T_anneal = 1273.15;

% chemical potentials from thermochemistry (KROGER G functions) or fixed
conditions.T_dep_matrix_mu_flag = 'On';
conditions.P_units = 'atm';
conditions.P_tot = 1;
conditions.mu_O_fixed = 0;           % only used when T_dep_matrix_mu_flag = 'Off'
conditions.mu_Ga2O3 = -10.22;        % only used when T_dep_matrix_mu_flag = 'Off' (eV/FU)

% ambient at the front (left, x=0) and back (right, x=L) faces: O2 partial
% pressure in conditions.P_units, turned into mu_Ga and mu_O by the ambient
% function (D3RP_Ga2O3_ambient_mu: O2 over Ga2O3)
conditions.ambient_mu_function = 'D3RP_Ga2O3_ambient_mu';
conditions.ambient_left = 1;
conditions.ambient_right = 1;

% initial state
% conditions.init_mode = 'equilibrium';   % equilibrium at T_anneal and ambient_init
conditions.init_mode = 'fullquench';       % equilibrium at T_init/ambient_init, then frozen
% conditions.init_mode = 'user';           % supply init_user_C / init_user_cbulk
conditions.T_init = 2073.15;               % e.g. melt growth
conditions.ambient_init = 0.02;            % pO2 during growth (P_units)

% elements with fixed total concentration (cm^-3) - Sn cannot leave the wafer
conditions.fixed_element_names = {'Sn'};
conditions.fixed_element_concs = 1e18;
