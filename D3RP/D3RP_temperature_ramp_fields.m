function fields = D3RP_temperature_ramp_fields()
% The stage fields of a temperature that changes during a stage
% (D3RP_temperature_ramp_pieces.m): run by D3RP_problem_run.m, not passed
% to KROGER.D3RP1D_TD.  Python: pykroger.d3rp.temperature_ramp.FIELDS.
fields = {'T_anneal', 'T_anneal_times_s', 'T_anneal_dT_max_K', 'temperature_times_s', 'temperature_K', 'temperature_dT_max_K'};
end
