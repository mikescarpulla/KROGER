function dgammaDc = D3RP_site_exclusion_coupling(siteExclusion, freeSites)
% d gamma_i / d c_k (cm^3) for every coupled pair (pair_i, pair_k) of site
% exclusion (npairs x J), from the free site fractions (S x J).
weights = siteExclusion.count(:, siteExclusion.pair_i).*siteExclusion.occupancy(:, siteExclusion.pair_k);
dgammaDc = weights'*(1./freeSites);
end
