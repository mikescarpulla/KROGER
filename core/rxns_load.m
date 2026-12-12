function rxns = rxns_load(src, defects, conditions)
% Loads a reaction database (.mat file holding the struct 'rxns', a KROGER
% JSON file (.json, rxns_save.m), or an rxns struct) and normalizes it to the D3RP rxns format (see
% rxns_finalize for the field list).
%
% Reactions are identified by species NAMES.  The index arrays (reactants,
% products) are the chargestate indices of the defect database the file was
% made with, and -k for electronic carrier k of conditions.carrier_names.  If a file has indices but no names (older KROGER rxns files,
% e.g. SQ_rxns_development/example_rxns.mat), the names are taken from the
% indices with this defect database.  If a file has both and they disagree,
% the names win and a warning is given; the returned index arrays are
% re-resolved against this defect database.
%
% Missing fields get defaults: rate_type 'diffusion', E_activation 0,
% coulomb_flag 1, kb_mode 'DetailedBalance', open_rxns true,
% frozen_rxns false, stoichiometry 1.
isFile = ischar(src);
if isFile
    [~, ~, extension] = fileparts(src);
    isJson = strcmpi(extension, '.json');
    if isJson
        S = kroger_json_read(src);
    else
        S = load(src);
    end
    hasRxns = isfield(S, 'rxns');
    if ~hasRxns
        error('rxns_load: file %s does not contain a variable named rxns', src)
    end
    r0 = S.rxns;
    from = src;
else
    r0 = src;
    from = '(struct)';
end

%% number of reactions
N = [];
hasNames = isfield(r0, 'reactant_names');
hasIdx = isfield(r0, 'reactants');
if hasNames
    N = size(local_cell(r0.reactant_names), 1);
elseif hasIdx
    N = size(r0.reactants, 1);
else
    error('rxns_load: rxns needs reactant_names or reactants')
end
hasNum = isfield(r0, 'num_rxns');
if hasNum
    badNum = r0.num_rxns ~= N;
    if badNum
        warning('rxns_load: num_rxns = %d but %d reactions are listed; using %d', r0.num_rxns, N, N)
    end
end

%% species of each reaction: names (authoritative) and indices
carNames = rxns_reserved(conditions);
[rn, ri, rs, nmis1] = local_species(r0, 'reactant_names', 'reactants', 'r_stoich', N, defects, carNames);
[pn, pi_, ps, nmis2] = local_species(r0, 'product_names', 'products', 'p_stoich', N, defects, carNames);
nmis = nmis1 + nmis2;
if nmis > 0
    warning('rxns_load: %d species names do not match the database index stored with them - the names are used', nmis)
end
rxns = struct();
rxns.format_version = 'D3RP rxns v1';
rxns.num_rxns = N;
rxns.reactant_names = rn;
rxns.reactants = ri;
rxns.r_stoich = rs;
rxns.product_names = pn;
rxns.products = pi_;
rxns.p_stoich = ps;

unknownNames = {};
for r = 1:N
    nk = size(rn, 2);
    for k = 1:nk
        isUnk = ~isempty(rn{r, k}) && ri(r, k) == 0;
        if isUnk
            unknownNames{end+1} = rn{r, k};
        end
    end
    nk = size(pn, 2);
    for k = 1:nk
        isUnk = ~isempty(pn{r, k}) && pi_(r, k) == 0;
        if isUnk
            unknownNames{end+1} = pn{r, k};
        end
    end
end
hasUnk = ~isempty(unknownNames);
if hasUnk
    unknownNames = unique(unknownNames);
    warning('rxns_load: species not in the defect database (their reactions will be dropped): %s', strjoin(unknownNames, ', '))
end

%% labels
defNames = cell(N, 1);
for r = 1:N
    defNames{r} = sprintf('rxn %d', r);
end
rxns.rxn_names = local_cellcol(r0, 'rxn_names', N, defNames);
rxns.rxn_category = local_cellcol(r0, 'rxn_category', N, repmat({'user'}, N, 1));
rxns.notes = local_cellcol(r0, 'notes', N, repmat({''}, N, 1));

%% rate laws
rxns.rate_type = local_cellcol(r0, 'rate_type', N, repmat({'diffusion'}, N, 1));
rxns.k0 = local_numcol(r0, 'k0', N, NaN);
rxns.sigma = local_numcol(r0, 'sigma', N, NaN);
rxns.capture_radius = local_numcol(r0, 'capture_radius', N, NaN);
rxns.coulomb_flag = local_numcol(r0, 'coulomb_flag', N, 1);
rxns.E_activation = local_numcol(r0, 'E_activation', N, 0);
rxns.kb_mode = local_cellcol(r0, 'kb_mode', N, repmat({'DetailedBalance'}, N, 1));
rxns.kb_k0 = local_numcol(r0, 'kb_k0', N, NaN);
rxns.open_rxns = logical(local_numcol(r0, 'open_rxns', N, 1));
rxns.frozen_rxns = logical(local_numcol(r0, 'frozen_rxns', N, 0));
rxns.delta_G = local_numcol(r0, 'delta_G', N, NaN);
oldDG = ~isfield(r0, 'kb_mode') && any(~isnan(rxns.delta_G));
if oldDG
    warning('rxns_load: the file stores delta_G but no kb_mode; kb is computed by detailed balance from the defect database and delta_G is ignored (set kb_mode = ''delta_G'' to use it)')
end
rxns.defects_file = '';
hasDF = isfield(r0, 'defects_file');
if hasDF
    rxns.defects_file = r0.defects_file;
end
rxns.creation_date = '';
hasCD = isfield(r0, 'creation_date');
if hasCD
    rxns.creation_date = r0.creation_date;
end

known = {'diffusion', 'arrhenius', 'SRH'};
for r = 1:N
    ok = any(strcmp(known, rxns.rate_type{r}));
    if ~ok
        error('rxns_load: reaction %d (%s) has unknown rate_type %s', r, rxns.rxn_names{r}, rxns.rate_type{r})
    end
end
knownKb = {'DetailedBalance', 'Eb_attempt', 'delta_G'};
for r = 1:N
    ok = any(strcmp(knownKb, rxns.kb_mode{r}));
    if ~ok
        error('rxns_load: reaction %d (%s) has unknown kb_mode %s', r, rxns.rxn_names{r}, rxns.kb_mode{r})
    end
end
fprintf('Loaded %d reactions from %s (%d open, %d frozen)\n', N, from, sum(rxns.open_rxns), sum(rxns.open_rxns & rxns.frozen_rxns));
end


function [nm, idx, st, nmis] = local_species(r0, fName, fIdx, fSt, N, defects, carNames)
% names, indices (re-resolved against this database) and stoichiometry
reserved = carNames;
hasNames = isfield(r0, fName);
hasIdx = isfield(r0, fIdx);
nmis = 0;
if hasNames
    nm = local_cell(r0.(fName));
else
    I = double(r0.(fIdx));
    nm = repmat({''}, N, size(I, 2));
    for r = 1:N
        nk = size(I, 2);
        for k = 1:nk
            nm{r, k} = local_name_from_code(I(r, k), defects, reserved);
        end
    end
end
for r = 1:N
    nk = size(nm, 2);
    for k = 1:nk
        isNull = isempty(nm{r, k});
        if isNull
            nm{r, k} = '';
        end
    end
end
if hasNames && hasIdx
    I = double(r0.(fIdx));
    sameSize = all(size(I) == size(nm));
    if sameSize
        for r = 1:N
            nk = size(nm, 2);
            for k = 1:nk
                isEmptyName = isempty(nm{r, k});
                if isEmptyName
                    continue
                end
                nmI = local_name_from_code(I(r, k), defects, reserved);
                mism = ~strcmp(nmI, nm{r, k});
                if mism
                    nmis = nmis + 1;
                end
            end
        end
    end
end
idx = zeros(size(nm));
for r = 1:N
    nk = size(nm, 2);
    for k = 1:nk
        idx(r, k) = rxns_code(nm{r, k}, defects, carNames);
    end
end
hasSt = isfield(r0, fSt);
if hasSt
    st = double(r0.(fSt));
    sameSize = all(size(st) == size(nm));
    if ~sameSize
        error('rxns_load: %s must have the size of %s', fSt, fName)
    end
else
    st = double(~cellfun(@isempty, nm));
end
st(cellfun(@isempty, nm)) = 0;
end


function nm = local_name_from_code(code, defects, reserved)
nm = '';
isRes = code < 0 && -code <= numel(reserved);
isCs = code > 0 && code <= defects.num_cs;
if isRes
    nm = reserved{-code};
elseif isCs
    nm = defects.cs_names{code};
end
end


function c = local_cell(v)
isCell = iscell(v);
if isCell
    c = v;
    for k = 1:numel(c)
        c{k} = char(c{k});
    end
else
    c = cellstr(v);
end
end


function v = local_cellcol(r0, f, N, dflt)
v = dflt;
hasIt = isfield(r0, f);
if hasIt
    v = local_cell(r0.(f));
    v = v(:);
    isOne = numel(v) == 1 && N > 1;
    if isOne
        v = repmat(v, N, 1);
    end
    bad = numel(v) ~= N;
    if bad
        error('rxns_load: field %s must have one entry per reaction', f)
    end
end
end


function v = local_numcol(r0, f, N, dflt)
v = dflt*ones(N, 1);
hasIt = isfield(r0, f);
if hasIt
    v = double(r0.(f));
    v = v(:);
    isOne = numel(v) == 1;
    if isOne
        v = v*ones(N, 1);
    end
    bad = numel(v) ~= N;
    if bad
        error('rxns_load: field %s must have one entry per reaction', f)
    end
end
end
