%% D3RP_Ga2O3_Set_QFL_Conditions.m
% Quasi-Fermi-level (steady-state) calculation: band electrons and holes
% are held at the quasi-Fermi levels EFn and EFp, and the chargestates of
% all defects and the self-trapped carriers follow from the capture /
% emission / trapping reactions of the rxns database
% (D3RP_qfl_steady_state.m).

% temperature of the measurement / operation (K)
conditions.qfl_T = 300;

% defect totals: 'fullquench' (equilibrium at T_init and ambient_init of the
% Thermo conditions, frozen), 'equilibrium' (at qfl_T and ambient_init), or
% 'user' (conditions.init_user_cbulk)
conditions.qfl_totals_mode = 'fullquench';

% quasi-Fermi levels, one entry per case (vectors of equal length)
%   'band_edges': EFn = Ec(T) - qfl_EFn_below_Ec,  EFp = Ev(T) + qfl_EFp_above_Ev
%   'absolute'  : qfl_EFn, qfl_EFp on the KROGER energy scale
conditions.qfl_EF_ref = 'band_edges';
conditions.qfl_EFp_above_Ev = linspace(4.0, 0.2, 39);
conditions.qfl_EFn_below_Ec = 0.1*ones(size(conditions.qfl_EFp_above_Ev));

% Newton tolerance on the log-balance residual
conditions.qfl_tol = 1e-11;
