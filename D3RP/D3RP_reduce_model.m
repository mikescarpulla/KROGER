function reduced = D3RP_reduce_model(model, keep)
% The model of the species keep (indices, every electronic carrier among
% them) with the reactions remapped; every reaction must involve kept
% species only.  Used by D3RP_transient_frozen_defects.m, which keeps the
% electronic carriers when every defect is frozen.  The fields that index
% the defect database by species (fam_names, fam_members, fam_dbindex,
% cs_map, def_map, dsel) are not used by D3RP_transient, so the reduced
% model has none; site exclusion (of frozen defects only,
% D3RP_reduced_solver_reason.m) has no effect and is dropped.
% pyKROGER: d3rp.reduced_solver.reduce_model.
keep = keep(:);
newIndex = zeros(model.Ns, 1);
newIndex(keep) = (1:numel(keep))';
reduced = model;
perSpecies = {'names', 'code', 'q', 'g', 'lnN', 'D', 'D_axes', 'D_depth', 'dm', 'fam', 'carrier', 'vth'};
for k = 1:numel(perSpecies)
    value = model.(perSpecies{k});
    reduced.(perSpecies{k}) = value(keep, :);
end
databaseMaps = {'fam_names', 'fam_members', 'fam_dbindex', 'cs_map', 'def_map', 'dsel', 'site_exclusion'};
for k = 1:numel(databaseMaps)
    if isfield(reduced, databaseMaps{k})
        reduced = rmfield(reduced, databaseMaps{k});
    end
end
% position-dependent bands (D3RP_band_profile.m): the rows of the kept species
if isfield(model, 'band_profile') && ~isempty(model.band_profile)
    reduced.band_profile.shift_g = model.band_profile.shift_g(keep, :);
    reduced.band_profile.shift_lnN = model.band_profile.shift_lnN(keep, :);
    if isfield(model.band_profile, 'image_g') && ~isempty(model.band_profile.image_g)
        reduced.band_profile.image_g = model.band_profile.image_g(keep, :);
    end
end
reduced.Ns = numel(keep);
if isfield(model, 'Ns_network')
    reduced.Ns_network = numel(keep);
end
if any(newIndex(model.icar) == 0)
    error('D3RP_reduce_model: every electronic carrier must be kept')
end
reduced.icar = newIndex(model.icar);
reduced.ie = newIndex(model.ie);
reduced.ih = newIndex(model.ih);

rx = model.rx;
for r = 1:model.R
    rx.reac{r} = newIndex(model.rx.reac{r});
    rx.prod{r} = newIndex(model.rx.prod{r});
    if any(rx.reac{r} == 0) || any(rx.prod{r} == 0)
        error('D3RP_reduce_model: reaction %s involves a species that is not kept', model.rx.label{r})
    end
end
rx.Mf = model.rx.Mf(:, keep);
rx.Mb = model.rx.Mb(:, keep);
rx.S = model.rx.S(keep, :);
rx.Sabs = model.rx.Sabs(keep, :);
rx.medB = model.rx.medB(:, keep);
isDiffusion = model.rx.rcode(:) == 1;
rx.diffpair(isDiffusion, :) = newIndex(model.rx.diffpair(isDiffusion, :));
isSRH = model.rx.rcode(:) == 3;
rx.jb(isSRH) = newIndex(model.rx.jb(isSRH));
rx.tri.i = newIndex(model.rx.tri.i);
rx.tri.k = newIndex(model.rx.tri.k);
if any(rx.tri.i == 0) || any(rx.tri.k == 0)
    error('D3RP_reduce_model: a reaction involves a species that is not kept')
end
reduced.rx = rx;
reduced.med.A = model.med.A(:, keep);
end
