function parameters = D3RP_hypothetical_AB_parameters()
% Parameters of the made-up binary semiconductor AB of the KROGER.D3RP1D and
% KROGER.D3RP1D_TD examples (E22-E24).  Every number is a placeholder chosen
% for the examples; none describes a real material.  Read once by
% D3RP_hypothetical_AB_setup.m and not stored anywhere else.
parameters.T_K = 300;
parameters.band_gap_eV = 2.0;
parameters.Nc_cm3 = 2e18;
parameters.Nv_cm3 = 1e19;
parameters.eps_r = 10;
parameters.electron_mobility_cm2_Vs = 500;
parameters.hole_mobility_cm2_Vs = 100;
parameters.electron_thermal_mass = 0.3;
parameters.hole_thermal_mass = 0.6;
parameters.acceptor_level_above_Ev_eV = 0.05;
parameters.acceptor_total_cm3 = 1e16;
parameters.donor_level_below_Ec_eV = 0.05;
parameters.donor_total_cm3 = 0.9e16;
parameters.donor_mobility_cm2_Vs = 10;
parameters.site_density_A_cm3 = 2.5e22;
parameters.site_density_B_cm3 = 2.5e22;
parameters.interstitial_site_density_cm3 = 5e22;
parameters.thickness_um = 10;
parameters.left_EF_above_Ev_eV = 1.0;
parameters.right_donor_concentration_cm3 = 0.9e16;
% Auger coefficients (cm6/s); 0 = no Auger reactions
parameters.auger_Cn_cm6_s = 0;
parameters.auger_Cp_cm6_s = 0;
end
