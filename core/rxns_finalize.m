function rxns = rxns_finalize(rl, defects, conditions, defects_file)
% Converts a reaction list (rxns_new / _rxns_add) into the rxns
% database struct saved in a .mat file and loaded by rxns_load.
%
% rxns fields (N = num_rxns; one row per reaction):
%   num_rxns, format_version
%   rxn_names {N x 1}, rxn_category {N x 1}, notes {N x 1}
%   reactant_names {N x kr}, reactants (N x kr), r_stoich (N x kr)
%   product_names  {N x kp}, products  (N x kp), p_stoich (N x kp)
%       names are the identifiers used by the simulation; the index arrays
%       hold the chargestate index in the defect database the file was made
%       with (KROGER compatible), 0 for an empty slot, and -k for
%       electronic carrier k of conditions.carrier_names
%   rate_type {N x 1}  'diffusion' | 'arrhenius' | 'SRH'
%   k0, sigma, capture_radius, coulomb_flag, E_activation   (N x 1, NaN = unused)
%   kb_mode {N x 1}    'DetailedBalance' | 'Eb_attempt' | 'delta_G'
%   kb_k0   (N x 1)    attempt frequency for 'Eb_attempt'
%   open_rxns (N x 1)  false = reaction is not part of the network
%   frozen_rxns (N x 1) true = reaction kept in the file but its rates are zero
%   delta_G (N x 1, eV)  user-specified standard reaction free energy, used
%       only with kb_mode 'delta_G' (NaN otherwise).  With 'DetailedBalance'
%       the reaction energetics come from the defect database alone, so they
%       are not stored here.
%   defects_file         defect database the index arrays refer to
%   creation_date
N = numel(rl.reac);
carNames = rxns_reserved(conditions);
kr = 1;
kp = 1;
for r = 1:N
    [u, ~] = local_unique(rl.reac{r});
    kr = max(kr, numel(u));
    [u, ~] = local_unique(rl.prod{r});
    kp = max(kp, numel(u));
end
rxns = struct();
rxns.format_version = 'D3RP rxns v1';
rxns.num_rxns = N;
rxns.rxn_names = rl.name(:);
rxns.rxn_category = rl.category(:);
rxns.notes = rl.notes(:);
rxns.reactant_names = repmat({''}, N, kr);
rxns.reactants = zeros(N, kr);
rxns.r_stoich = zeros(N, kr);
rxns.product_names = repmat({''}, N, kp);
rxns.products = zeros(N, kp);
rxns.p_stoich = zeros(N, kp);
for r = 1:N
    [u, n] = local_unique(rl.reac{r});
    for k = 1:numel(u)
        rxns.reactant_names{r, k} = u{k};
        rxns.reactants(r, k) = rxns_code(u{k}, defects, carNames);
        rxns.r_stoich(r, k) = n(k);
    end
    [u, n] = local_unique(rl.prod{r});
    for k = 1:numel(u)
        rxns.product_names{r, k} = u{k};
        rxns.products(r, k) = rxns_code(u{k}, defects, carNames);
        rxns.p_stoich(r, k) = n(k);
    end
end
unknown = any(rxns.reactants == 0 & ~cellfun(@isempty, rxns.reactant_names), 2);
unknown = unknown | any(rxns.products == 0 & ~cellfun(@isempty, rxns.product_names), 2);
hasUnknown = any(unknown);
if hasUnknown
    r = find(unknown, 1);
    error('rxns_finalize: reaction %d (%s) uses a species that is not in the defect database', r, rxns.rxn_names{r})
end
rxns.rate_type = rl.rate_type(:);
rxns.k0 = rl.k0(:);
rxns.sigma = rl.sigma(:);
rxns.capture_radius = rl.capture_radius(:);
rxns.coulomb_flag = rl.coulomb_flag(:);
rxns.E_activation = rl.E_activation(:);
rxns.kb_mode = rl.kb_mode(:);
rxns.kb_k0 = rl.kb_k0(:);
rxns.delta_G = rl.delta_G(:);
rxns.open_rxns = logical(rl.open(:));
rxns.frozen_rxns = logical(rl.frozen(:));

%% charge and atom balance (checked with the full species list)
en = rxns_energetics(rxns, defects, conditions, conditions.T_anneal);
badQ = find(abs(en.dq) > 1e-12);
hasBadQ = ~isempty(badQ);
if hasBadQ
    error('rxns_finalize: reaction %d (%s) does not conserve charge', badQ(1), rxns.rxn_names{badQ(1)})
end
badM = find(any(abs(en.ddm) > 1e-12, 2));
hasBadM = ~isempty(badM);
if hasBadM
    error('rxns_finalize: reaction %d (%s) does not conserve atoms', badM(1), rxns.rxn_names{badM(1)})
end
rxns.defects_file = defects_file;
rxns.creation_date = datestr(now, 'yyyy-mm-dd HH:MM');
end


function [u, n] = local_unique(list)
% unique names in order of first appearance, with their counts
u = {};
n = [];
for k = 1:numel(list)
    j = find(strcmp(u, list{k}));
    isNew = isempty(j);
    if isNew
        u{end+1} = list{k};
        n(end+1) = 1;
    else
        n(j) = n(j) + 1;
    end
end
end
