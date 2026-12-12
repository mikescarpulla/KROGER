function defects = defects_db_load(src)
% Loads a KROGER defect database (a .mat file name containing the struct
% 'defects', a KROGER JSON file (.json, defects_db_save.m), a spreadsheet in
% the layout of workflow_helpers/KROGER Defect Database Template.xlsx
% (defects_db_from_xlsx.m), or the defects struct itself) and normalizes the field names so that both the older KROGER
% naming (cs_dHo, cs_charge, chargestate_names, ...), the earlier kinetic
% naming (defects_cs_lo, cs_D_Doo, cs_D_Emig, cs_num_sites_used) and the
% current naming (cs_Eform, cs_q, cs_names, cs_indices_lo, cs_Do, ...) work.
% The returned struct uses the newer KROGER names only; the duplicate alias
% fields some KROGER files carry (num_cs, defect_cs_lo/hi, cs_prefactor) are
% not copied, so every quantity exists once.
%
% Kinetic fields, created with defaults if missing:
%   cs_Do, cs_Emigration            diffusion (per chargestate)
%   cs_D_reference_direction, cs_D_axes_prefactor, cs_D_axes_Eact
%                                  shape of the diffusion tensor (default
%                                  isotropic; core/diffusion_coefficients.m)
%   cs_formation_vibrational_entropy  per chargestate [] or a table
%                                  [T (K), dS_vib (kB)] (default: none, the
%                                  per-atom estimate; core/defect_vibrational_TdS.m)
%   cs_diffusion_mediator_name     mediator of each chargestate ('' = none);
%                                  converted from cs_diffusion_mediator_index
%                                  (KROGER SQ format) if only that is present
%   defect_is_complex, defect_constituents, defect_relax_parent
% Kept when present: defect_source_names (the 0D database name each defect
% was built from by defects_db_add_defect, e.g. V_{GaI} for V_{Ga1}).
% Reaction properties (SRH cross sections, relaxation barriers, ...) are not
% part of the defect database; they live in the rxns database.
isFile = ischar(src) || isstring(src);
if isFile
    src = char(src);
    [~, ~, extension] = fileparts(src);
    isJson = strcmpi(extension, '.json');
    isSpreadsheet = any(strcmpi(extension, {'.xlsx', '.xls', '.xlsm'}));
    if isJson
        S = kroger_json_read(src);
    elseif isSpreadsheet
        S.defects = defects_db_from_xlsx(src);
    else
        S = load(src);
    end
    hasDefects = isfield(S, 'defects');
    if ~hasDefects
        error('defects_db_load: file %s does not contain a variable named defects', src)
    end
    d = S.defects;
else
    d = src;
end
defects = struct();

defects.cs_names = local_names(local_get(d, {'cs_names', 'chargestate_names', 'chargestatenames'}));
defects.defect_names = local_names(local_get(d, {'defect_names', 'defectnames'}));
defects.element_names = local_names(local_get(d, {'element_names', 'elementnames'}));
defects.element_names = defects.element_names(:)';
mu_names = local_get(d, {'mu_names'});
if ~isempty(mu_names)
    defects.mu_names = local_names(mu_names)';
end
mu_names_u = local_get(d, {'mu_names_with_units'});
if ~isempty(mu_names_u)
    defects.mu_names_with_units = local_names(mu_names_u)';
end

defects.cs_q = double(local_col(local_get(d, {'cs_q', 'cs_charge', 'charge'})));
defects.cs_Eform = double(local_col(local_get(d, {'cs_Eform', 'cs_dHo', 'dHo'})));
defects.cs_dm = double(local_get(d, {'cs_dm', 'dm'}));
defects.cs_num_each_site = double(local_get(d, {'cs_num_each_site', 'cs_num_sites_used', 'sites'}));

ncs = numel(defects.cs_q);
ndef = numel(defects.defect_names);
nel = size(defects.cs_dm, 2);
defects.num_cs = ncs;
defects.num_defects = ndef;
defects.num_elements = nel;

lo = local_get(d, {'cs_indices_lo', 'defects_cs_lo', 'defect_cs_lo'});
hi = local_get(d, {'cs_indices_hi', 'defects_cs_hi', 'defect_cs_hi'});
defects.cs_indices_lo = double(local_col(lo));
defects.cs_indices_hi = double(local_col(hi));

cs_defect_ID = zeros(ncs, 1);
for k = 1:ndef
    cs_defect_ID(defects.cs_indices_lo(k):defects.cs_indices_hi(k)) = k;
end

defects.cs_degen_factor_elec = local_default(d, {'cs_degen_factor_elec'}, ones(ncs, 1));
defects.cs_degen_factor_config = local_default(d, {'cs_degen_factor_config'}, ones(ncs, 1));
defects.cs_site_prefactor = local_default(d, {'cs_site_prefactor'}, 1.91e22*ones(ncs, 1));
pref = local_get(d, {'cs_tot_prefactor', 'cs_prefactor', 'pre'});
if isempty(pref)
    pref = defects.cs_degen_factor_elec.*defects.cs_degen_factor_config.*defects.cs_site_prefactor;
end
defects.cs_tot_prefactor = double(local_col(pref));

% diffusion: per-chargestate values preferred, per-defect values expanded
D0 = double(local_col(local_get(d, {'cs_Do', 'cs_D_Doo'})));
Em = double(local_col(local_get(d, {'cs_Emigration', 'cs_D_Emig'})));
defects.cs_Do = local_expand(D0, defects, cs_defect_ID, 0);
defects.cs_Emigration = local_expand(Em, defects, cs_defect_ID, 1);
% shape of the diffusion tensor (core/diffusion_coefficients.m); isotropic by default
reference_directions = local_get(d, {'cs_D_reference_direction'});
if isempty(reference_directions)
    reference_directions = repmat({''}, ncs, 1);
end
defects.cs_D_reference_direction = local_names(reference_directions);
axes_prefactor = local_get(d, {'cs_D_axes_prefactor'});
if isempty(axes_prefactor)
    axes_prefactor = ones(ncs, 3);
end
axes_Eact = local_get(d, {'cs_D_axes_Eact'});
if isempty(axes_Eact)
    axes_Eact = zeros(ncs, 3);
end
defects.cs_D_axes_prefactor = double(axes_prefactor);
defects.cs_D_axes_Eact = double(axes_Eact);

% formation vibrational entropy vs T (core/defect_vibrational_TdS.m); none by default
vibrational_tables = local_get(d, {'cs_formation_vibrational_entropy'});
if isempty(vibrational_tables)
    vibrational_tables = cell(ncs, 1);
end
% from JSON: tables of the same size come back as one ncs x n x 2 array
isStacked = isnumeric(vibrational_tables) && ndims(vibrational_tables) == 3;
if isStacked
    stacked = vibrational_tables;
    vibrational_tables = cell(size(stacked, 1), 1);
    for k = 1:size(stacked, 1)
        vibrational_tables{k} = reshape(stacked(k, :, :), size(stacked, 2), size(stacked, 3));
    end
end
badSize = ~iscell(vibrational_tables) || numel(vibrational_tables) ~= ncs;
if badSize
    error('defects_db_load: cs_formation_vibrational_entropy must be a cell with one entry per chargestate')
end
vibrational_tables = vibrational_tables(:);
for k = 1:ncs
    vibrational_tables{k} = defects_db_check_vibrational_entropy(vibrational_tables{k}, defects.cs_names{k});
end
defects.cs_formation_vibrational_entropy = vibrational_tables;

% mediated diffusion: mediator names (KROGER SQ files store indices)
mn = local_get(d, {'cs_diffusion_mediator_name'});
mi = double(local_col(local_get(d, {'cs_diffusion_mediator_index'})));
hasMn = ~isempty(mn);
if hasMn
    mn = local_names(mn);
else
    mn = repmat({''}, ncs, 1);
    hasMi = ~isempty(mi);
    if hasMi
        for k = 1:ncs
            isSet = mi(k) > 0;
            if isSet
                mn{k} = defects.cs_names{mi(k)};
            end
        end
    end
end
defects.cs_diffusion_mediator_name = mn;

defects.cs_is_placeholder = logical(local_default(d, {'cs_is_placeholder'}, zeros(ncs, 1)));

% defect level D3RP fields
defects.defect_is_complex = logical(local_default(d, {'defect_is_complex'}, zeros(ndef, 1)));
cons = local_get(d, {'defect_constituents'});
if isempty(cons)
    cons = repmat({''}, ndef, 2);
end
defects.defect_constituents = cons;
rp = local_get(d, {'defect_relax_parent'});
if isempty(rp)
    rp = repmat({''}, ndef, 1);
end
defects.defect_relax_parent = local_names(rp);
source_names = local_get(d, {'defect_source_names'});
if ~isempty(source_names)
    defects.defect_source_names = local_names(source_names);
end
end


function v = local_get(d, names)
v = [];
for k = 1:numel(names)
    hasIt = isfield(d, names{k});
    if hasIt
        v = d.(names{k});
        return
    end
end
end


function v = local_default(d, names, dflt)
v = local_get(d, names);
if isempty(v)
    v = dflt;
end
v = double(local_col(v));
end


function v = local_col(v)
v = v(:);
end


function c = local_names(v)
% converts MATLAB string arrays, char matrices, or cell arrays to a column cellstr
isCell = iscell(v);
isChar = ischar(v);
if isCell
    c = v(:);
    for k = 1:numel(c)
        c{k} = char(c{k});
    end
elseif isChar
    c = cellstr(v);
else
    c = cellstr(v);
    c = c(:);
end
end


function out = local_expand(v, defects, cs_defect_ID, isEm)
ncs = defects.num_cs;
ndef = defects.num_defects;
isEmpty = isempty(v);
if isEmpty
    if isEm
        out = 1.5*ones(ncs, 1);
    else
        out = 1e-3*ones(ncs, 1);
    end
    return
end
isPerCs = numel(v) == ncs;
isPerDef = numel(v) == ndef;
if isPerCs
    out = v;
elseif isPerDef
    out = v(cs_defect_ID);
else
    error('diffusion parameters must have one entry per chargestate or per defect')
end
end
