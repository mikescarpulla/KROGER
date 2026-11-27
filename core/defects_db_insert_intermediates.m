function defects_out = defects_db_insert_intermediates(defects, defect_list, U, degen_elec)
% Inserts the missing intermediate chargestates of negative-U centers into a
% KROGER defect database (current field names), so that every charge change
% is a one-carrier step that the reaction generator (rxns_generate) can
% link by capture and emission.
%
% A negative-U center skips a charge state in equilibrium (e.g. V_Te: +2
% and 0 only).  Physically the intermediate (V_Te^+1) still exists - it is
% metastable, never the majority state - and the two-electron transition
% proceeds through it: capture of the first carrier, then fast capture (or
% emission) of the second.  Putting the intermediate in the database with an
% energy set by the effective correlation energy U reproduces this
% sequential kinetics exactly, keeps detailed balance, and changes the
% equilibrium only by the small population of the intermediate.  Its
% quasi-steady state is what an implicit two-carrier rate law would assume.
%
% For a gap between chargestates qa > qb (formation energies Ea, Eb at
% EF = 0, m = qa - qb >= 2) the intermediates q = qa - j (j = 1..m-1) get
%   E(q) = Ea + (j/m)*(Eb - Ea) - U/2
% For m = 2 this puts the two one-electron levels at
%   e(qa/q) = e(qa/qb) - U/2,   e(q/qb) = e(qa/qb) + U/2   (U = e(q/qb) - e(qa/q))
% around the two-electron level e(qa/qb) given by the database; U < 0 makes
% the intermediate unstable at every EF (by |U|/2 at e(qa/qb)).
%
% Inputs
%   defects      KROGER defect database struct (current names: cs_names,
%                cs_q, cs_Eform, cs_indices_lo/hi, defect_names, num_cs;
%                convert older files first, workflow_helpers/
%                convert_defects_db_to_current_names.m)
%   defect_list  cell array of defect names to treat, or 'all' (every defect
%                with a charge-state gap)
%   U            effective correlation energy (eV): scalar, or one per entry
%                of defect_list.  Placeholder if not known (e.g. -0.3).
%   degen_elec   electronic degeneracy of the intermediates (default 2: an
%                unpaired electron between two closed-shell states)
% Output: the database with the intermediates inserted (every per-chargestate
% field gets a row; values are copied from the higher-charge neighbour
% except name, charge, energy, electronic degeneracy and total prefactor),
% cs_is_placeholder = 1 for the new rows, and the index fields (num_cs,
% cs_indices_lo/hi, cs_ID, defect_num_cs_per) rebuilt.  Fields that hold
% chargestate indices (cs_diffusion_mediator_index) are renumbered.
if nargin < 4
    degen_elec = 2;
end
need = {'cs_names', 'cs_q', 'cs_Eform', 'cs_indices_lo', 'cs_indices_hi', 'defect_names'};
for k = 1:numel(need)
    if ~isfield(defects, need{k})
        error('defects_db_insert_intermediates: field %s is missing - convert the database to the current names first', need{k})
    end
end
ncs = numel(defects.cs_q);
ndef = numel(defects.defect_names);
dnames = cellstr(defects.defect_names(:));
isAll = ischar(defect_list) && strcmp(defect_list, 'all');
if isAll
    sel = 1:ndef;
    Uv = U(1)*ones(1, ndef);
else
    sel = zeros(1, numel(defect_list));
    Uv = zeros(1, ndef);
    for k = 1:numel(defect_list)
        f = find(strcmp(dnames, defect_list{k}));
        if isempty(f)
            error('defects_db_insert_intermediates: defect %s is not in the database', defect_list{k})
        end
        sel(k) = f(1);
        if numel(U) == 1
            Uv(f(1)) = U;
        else
            Uv(f(1)) = U(k);
        end
    end
end
if any(Uv(sel) >= 0)
    warning('defects_db_insert_intermediates: U >= 0 makes the inserted intermediate stable somewhere in the gap; a negative-U center needs U < 0')
end

%% new row order: every old chargestate, followed by the intermediates of a
%% gap whose higher-charge member it is
src = [];
newq = [];
newE = [];
isNew = [];
lo = defects.cs_indices_lo(:);
hi = defects.cs_indices_hi(:);
newLo = zeros(ndef, 1);
newHi = zeros(ndef, 1);
for d = 1:ndef
    idx = (lo(d):hi(d))';
    qd = defects.cs_q(idx);
    Ed = defects.cs_Eform(idx);
    newLo(d) = numel(src) + 1;
    for m = 1:numel(idx)
        i = idx(m);
        src(end+1, 1) = i;
        newq(end+1, 1) = defects.cs_q(i);
        newE(end+1, 1) = defects.cs_Eform(i);
        isNew(end+1, 1) = 0;
        if ~ismember(d, sel)
            continue
        end
        % next lower charge present in this defect
        lower = qd(qd < qd(m));
        if isempty(lower)
            continue
        end
        qb = max(lower);
        gap = qd(m) - qb;
        if gap < 2
            continue
        end
        Eb = Ed(find(qd == qb, 1));
        for j = 1:gap-1
            src(end+1, 1) = i;
            newq(end+1, 1) = qd(m) - j;
            newE(end+1, 1) = Ed(m) + (j/gap)*(Eb - Ed(m)) - Uv(d)/2;
            isNew(end+1, 1) = 1;
        end
    end
    newHi(d) = numel(src);
end
isNew = logical(isNew);
nnew = numel(src);
old2new = zeros(ncs, 1);
old2new(src(~isNew)) = find(~isNew);

%% copy every per-chargestate field
defects_out = defects;
fn = fieldnames(defects);
notPerCs = {'cs_indices_lo', 'cs_indices_hi', 'element_names', 'elementnames', 'mu_names', 'mu_names_with_units', 'num_sites'};
for k = 1:numel(fn)
    v = defects.(fn{k});
    isDefectLevel = strncmp(fn{k}, 'defect', 6) || any(strcmp(fn{k}, notPerCs));
    if size(v, 1) == ncs && ncs > 1 && ~isstruct(v) && ~isDefectLevel
        defects_out.(fn{k}) = v(src, :);
    end
end

%% intermediates: name, charge, energy, degeneracy, prefactor, placeholder flag
names = defects_out.cs_names;
for r = find(isNew)'
    nm = local_rename(char(defects.cs_names(src(r))), newq(r));
    if iscell(names)
        names{r} = nm;
    else
        names(r) = string(nm);
    end
end
defects_out.cs_names = names;
defects_out.cs_q(isNew) = newq(isNew);
defects_out.cs_Eform(isNew) = newE(isNew);
if isfield(defects_out, 'cs_degen_factor_elec')
    defects_out.cs_degen_factor_elec(isNew) = degen_elec;
end
hasFactors = isfield(defects_out, 'cs_degen_factor_elec') && isfield(defects_out, 'cs_degen_factor_config') && isfield(defects_out, 'cs_site_prefactor');
if hasFactors && isfield(defects_out, 'cs_tot_prefactor')
    defects_out.cs_tot_prefactor(isNew) = defects_out.cs_degen_factor_elec(isNew).*defects_out.cs_degen_factor_config(isNew).*defects_out.cs_site_prefactor(isNew);
end
ph = zeros(nnew, 1);
if isfield(defects, 'cs_is_placeholder')
    ph = double(defects.cs_is_placeholder(src));
end
ph(isNew) = 1;
defects_out.cs_is_placeholder = ph;

%% fields holding chargestate indices
idxFields = {'cs_diffusion_mediator_index'};
for k = 1:numel(idxFields)
    f = idxFields{k};
    if isfield(defects_out, f)
        v = defects_out.(f);
        pos = v > 0;
        v(pos) = old2new(v(pos));
        defects_out.(f) = v;
    end
end

%% index fields
defects_out.num_cs = nnew;
defects_out.cs_indices_lo = newLo;
defects_out.cs_indices_hi = newHi;
defects_out.defect_num_cs_per = newHi - newLo + 1;
cs_ID = zeros(nnew, 1);
for d = 1:ndef
    cs_ID(newLo(d):newHi(d)) = d;
end
defects_out.cs_ID = cs_ID;
for r = find(isNew)'
    fprintf('defects_db_insert_intermediates: added %s (E_form = %.3f eV at EF = 0)\n', char(defects_out.cs_names(r)), defects_out.cs_Eform(r));
end
end


function nm = local_rename(nm, q)
% replace the charge in the last ^{...} of a chargestate name
if q == 0
    qs = '0';
else
    qs = sprintf('%+d', q);
end
k = strfind(nm, '^{');
if isempty(k)
    nm = [nm '^{' qs '}'];
    return
end
k = k(end);
e = strfind(nm(k:end), '}');
if isempty(e)
    nm = [nm(1:k+1) qs '}'];
    return
end
nm = [nm(1:k+1) qs nm(k+e(1)-1:end)];
end
