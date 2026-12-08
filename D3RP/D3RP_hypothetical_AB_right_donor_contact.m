function [conditions, mu_M] = D3RP_hypothetical_AB_right_donor_contact(conditions, defects, rxns, concentration)
% Sets mu_M of conditions.ambient_right so that the right surface holds M_i
% (all chargestates) at concentration (cm^-3), with the surface Fermi level
% at the bulk value of the initial state (ohmic contact) and the lattice-gas
% statistics of the interstitial site (site exclusion).  Returns the
% conditions and mu_M (eV).
T = conditions.T_anneal;
kT = conditions.kB*T;
model = kinetic_network(defects, conditions, T, rxns);
[~, E_ref] = D3RP_initial_bulk(model, conditions, defects, rxns, T, conditions.init_mode);
element = find(strcmp(defects.element_names, 'M'));
members = find(model.dm(:, element) ~= 0);
% dilute concentrations at mu_M = 0, then the lattice gas of the site
dilute = exp(model.lnN(members) - (model.g(members) + model.q(members)*E_ref)/kT);
siteExclusion = D3RP_site_exclusion_setup(model, conditions, defects);
occupied = concentration;
if ~isempty(siteExclusion)
    sites = conditions.num_sites(siteExclusion.site_types(1));
    occupied = concentration*sites/(sites - concentration);
end
mu_M = kT*log(occupied/sum(dilute));
conditions.ambient_right(element) = mu_M;
end
