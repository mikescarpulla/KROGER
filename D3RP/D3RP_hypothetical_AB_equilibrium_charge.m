function [rho, d_rho, p, acceptor, donor] = D3RP_hypothetical_AB_equilibrium_charge(psi, E_ref, kT, Ec, Ev, Nc, Nv, Eform, prefactor, charge, acceptorStates, donorStates, mu_M, sites, acceptorTotal)
% Equilibrium charge density (cm^-3, units of e) of the made-up AB
% semiconductor and its derivative w.r.t. psi (V), for the independent
% Poisson-Boltzmann check of example E22: Boltzmann carriers and X_B
% chargestates at the local Fermi level E_ref + psi (fixed X_B total), M_i in
% equilibrium with mu_M with the lattice-gas statistics of the interstitial
% sites (sites, cm^-3).
EF_local = E_ref + psi;
n = Nc*exp(-(Ec - EF_local)/kT);
p = Nv*exp(-(EF_local - Ev)/kT);
weightNeutral = prefactor(acceptorStates(1))*exp(-(Eform(acceptorStates(1)) + charge(acceptorStates(1))*EF_local)/kT);
weightCharged = prefactor(acceptorStates(2))*exp(-(Eform(acceptorStates(2)) + charge(acceptorStates(2))*EF_local)/kT);
fraction = weightCharged./(weightNeutral + weightCharged);
acceptor = acceptorTotal*fraction;
d_acceptor = acceptor.*(1 - fraction)/kT;
diluteCharged = prefactor(donorStates(1))*exp(-(Eform(donorStates(1)) - mu_M + charge(donorStates(1))*EF_local)/kT);
diluteNeutral = prefactor(donorStates(2))*exp(-(Eform(donorStates(2)) - mu_M + charge(donorStates(2))*EF_local)/kT);
Z = diluteCharged + diluteNeutral;
donor = diluteCharged*sites./(sites + Z);
d_donor = -donor/kT.*(1 - diluteCharged./(sites + Z));
rho = p - n - acceptor + donor;
d_rho = -p/kT - n/kT - d_acceptor + d_donor;
end
