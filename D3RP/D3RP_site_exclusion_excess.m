function [gamma, freeSites] = D3RP_site_exclusion_excess(siteExclusion, c)
% Excess chemical potential gamma (Ns x J, units of kBT) of site exclusion and
% the free fraction 1 - theta (S x J) of each limited site type, for the
% concentrations c (Ns x J).  See D3RP_site_exclusion_setup.m.
smallestFree = 1e-30;
freeSites = max(1 - siteExclusion.occupancy*c, smallestFree);
gamma = -siteExclusion.count'*log(freeSites);
end
