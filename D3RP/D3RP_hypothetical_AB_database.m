function defects = D3RP_hypothetical_AB_database(parameters, kB)
% Defect database of the made-up AB semiconductor: X_B (0/-1, shallow
% acceptor at Ev + acceptor_level_above_Ev_eV, immobile) and M_i (+1/0,
% shallow donor at Ec - donor_level_below_Ec_eV, mobile).  Formation energies
% are at EF = Ev = 0 and mu = 0; their absolute values do not matter in the
% examples because the X and M totals are fixed (bulk) or set through mu_M
% (right surface).  The diffusivity of M_i follows from its mobility by the
% Einstein relation at T_K, D = mobility*kB*T.  Sites: A, B, interstitial.
Eg = parameters.band_gap_eV;
acceptorLevel = parameters.acceptor_level_above_Ev_eV;
donorLevel = Eg - parameters.donor_level_below_Ec_eV;
EformAcceptorNeutral = 1.0;
EformDonorNeutral = 2.0;
D_donor = parameters.donor_mobility_cm2_Vs*kB*parameters.T_K;
source.element_names = {'A', 'B', 'X', 'M'};
source.defect_names = {'X_{B}', 'M_{i}'};
source.cs_names = {'X_{B}^{0}', 'X_{B}^{-1}', 'M_{i}^{+1}', 'M_{i}^{0}'};
source.cs_q = [0; -1; 1; 0];
source.cs_Eform = [EformAcceptorNeutral; EformAcceptorNeutral + acceptorLevel; EformDonorNeutral - donorLevel; EformDonorNeutral];
source.cs_dm = [0 -1 1 0; 0 -1 1 0; 0 0 0 1; 0 0 0 1];
source.cs_num_each_site = [0 1 0; 0 1 0; 0 0 1; 0 0 1];
source.cs_indices_lo = [1; 3];
source.cs_indices_hi = [2; 4];
source.cs_degen_factor_elec = [1; 1; 1; 1];
source.cs_degen_factor_config = [1; 1; 1; 1];
source.cs_Do = [0; 0; D_donor; D_donor];
source.cs_Emigration = [0; 0; 0; 0];
defects = defects_db_load(source);
end
