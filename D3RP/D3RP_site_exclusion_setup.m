function siteExclusion = D3RP_site_exclusion_setup(model, conditions, defects)
% Site exclusion (lattice-gas statistics) for KROGER.D3RP1D and KROGER.D3RP1D_TD.
%
% With site exclusion the species on a limited site type s (site density
% N_s = conditions.num_sites(s)) cannot exceed the number of sites: the
% chemical potential of species i gets the excess term
%     kBT*gamma_i,   gamma_i = -sum_s n_is*ln(1 - theta_s),
%     theta_s = sum_k n_ks*c_k/N_s   (fraction of the s sites that are occupied)
% with n_is = defects.cs_num_each_site (sites of type s used by one defect i).
% In equilibrium c_i/(1 - theta_s)^n_is follows the Boltzmann law, so the
% concentration on the site saturates at N_s.  D3RP carries gamma in the
% same slot as the degeneracy correction of the electronic carriers: the
% Scharfetter-Gummel fluxes follow the gradient of the full electrochemical
% potential (zero flux in equilibrium), the surface (Dirichlet) values
% include the exclusion (D3RP_site_exclusion_surface.m), and so do the local
% chemical potentials of D3RP_postprocess.m.  This is the volume exclusion
% of the ions in Driftfusion, written for KROGER's site types.
%
% Inputs: conditions.site_exclusion_site_types (site types to limit, 1-based
% columns of cs_num_each_site; missing or empty = no site exclusion) and
% conditions.num_sites (cm^-3, one entry per site type).
% Returns [] without site exclusion, otherwise a struct with
%   site_types (1 x S), count (S x Ns, sites used by one particle),
%   occupancy (S x Ns, count/N_s), species (indices on limited sites),
%   pair_i, pair_k (column vectors: d gamma_i/d c_k ~= 0, i = k included).
%
% Limitation: reactions that change how many sites of a limited type are
% occupied (Frenkel pairs, complex formation with an interstitial, ...)
% would need site-blocking factors in their rates; such networks are
% refused.  Reactions that keep the occupancy (capture and emission,
% charge transfer on one site) are consistent as they are.
siteExclusion = [];
hasTypes = isfield(conditions, 'site_exclusion_site_types');
if ~hasTypes
    return
end
siteTypes = reshape(conditions.site_exclusion_site_types, 1, []);
if isempty(siteTypes)
    return
end
if ~isfield(conditions, 'num_sites')
    error('site exclusion needs conditions.num_sites (cm^-3, one entry per site type)')
end
numSites = reshape(conditions.num_sites, 1, []);
outOfRange = any(siteTypes < 1) || any(siteTypes > numel(numSites));
if outOfRange
    error('conditions.site_exclusion_site_types must be site types 1..%d', numel(numSites))
end
density = numSites(siteTypes);
if any(~(density > 0))
    error('site exclusion: the limited site types need positive conditions.num_sites')
end
Ns = model.Ns;
count = zeros(numel(siteTypes), Ns);
for i = 1:Ns
    isDatabaseSpecies = (model.carrier(i) == 0) && (model.code(i) > 0);
    if isDatabaseSpecies
        count(:, i) = defects.cs_num_each_site(model.code(i), siteTypes)';
    end
end
if any(count(:) < 0)
    error('site exclusion: cs_num_each_site must not be negative on the limited site types')
end
occupancy = count./density(:);
species = find(any(count > 0, 1));
coupling = (count'*occupancy) ~= 0;
[pairI, pairK] = find(coupling);
% reactions must keep the occupancy of the limited sites
if model.R > 0
    rx = model.rx;
    change = full((rx.Mb - rx.Mf)*count');
    bad = find(any(abs(change) > 1e-12, 2));
    if ~isempty(bad)
        shown = bad(1:min(5, numel(bad)));
        error('site exclusion: %d reaction(s) change the occupancy of a limited site type (%s); site-blocking factors of the rates are not implemented - close these reactions or remove the site type from conditions.site_exclusion_site_types', numel(bad), strjoin(rx.label(shown), ', '))
    end
end
siteExclusion.site_types = siteTypes;
siteExclusion.count = count;
siteExclusion.occupancy = occupancy;
siteExclusion.species = species;
siteExclusion.pair_i = pairI(:);
siteExclusion.pair_k = pairK(:);
end
