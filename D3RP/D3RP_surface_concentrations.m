function c = D3RP_surface_concentrations(model, conditions, bc, EFs)
% Surface values (cm^-3) of the Dirichlet species of bc at the surface Fermi
% level EFs (eV): mobile electronic carriers at EFs, exchanging species in
% equilibrium with the ambient and EFs (with site exclusion if set).  Used
% when the surface Fermi level is an unknown (conditions.EFs_ref =
% 'equilibrium', bc.EF_free, D3RP_surface_bc.m); zero for the other species.
% (pyKROGER: d3rp/geometry.py, surface_concentrations)
kT = conditions.kB*conditions.T_anneal;
b = model.bands;
Ns = model.Ns;
c = zeros(Ns, 1);
isDirichlet = bc.type == 1;
isCarrier = model.carrier(:) > 0;
carrierConcentrations = carrier_concentrations(EFs, kT, b.Ec, b.Ev, b.Nc, b.Nv, conditions);
setCarrier = find(isDirichlet & isCarrier);
c(setCarrier) = carrierConcentrations(model.carrier(setCarrier));
exchanging = isDirichlet & ~isCarrier;
lncDilute = -Inf(Ns, 1);
lncDilute(exchanging) = bc.lnc_at_EF0(exchanging) - model.q(exchanging)*EFs/kT;
c(exchanging) = exp(min(lncDilute(exchanging), 690));
hasSiteExclusion = isfield(model, 'site_exclusion') && ~isempty(model.site_exclusion);
if hasSiteExclusion && any(exchanging)
    cExcluded = D3RP_site_exclusion_surface(model.site_exclusion, lncDilute, exchanging);
    c(exchanging) = cExcluded(exchanging);
end
end
