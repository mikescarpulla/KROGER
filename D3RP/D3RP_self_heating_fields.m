function fields = D3RP_self_heating_fields()
% The stage fields of self-heating of the wafer (D3RP_self_heating_setup.m):
% run by D3RP_problem_run.m, not passed to KROGER.D3RP1D_TD.  Python:
% pykroger.d3rp.self_heating.FIELDS.
fields = {'self_heating_flag', 'self_heating_thermal_resistance_K_W', 'self_heating_heat_capacity_J_K', 'self_heating_power_W', 'self_heating_power_times_s', 'self_heating_dT_max_K'};
end
