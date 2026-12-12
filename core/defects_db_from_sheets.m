function source = defects_db_from_sheets(chargestate_cells, defect_cells)
% Defect database (KROGER source struct, for defects_db_load.m) from the two
% sheets of the KROGER Defect Database Template spreadsheet, given as cell
% arrays (readcell; blank cells may be [], NaN or missing).
% Chargestates sheet: the header row is the row with 'Chargestate Name';
% columns by header (case and spaces ignored at the ends):
%   'Chargestate Name', 'Defect ID ...', 'Charge', 'dHo ...' (formation
%   energy at EF = Ev, mu = 0), 'Electronic Degeneracy', 'Spin Degeneracy
%   ...', 'Configurational Degeneracy ...', optional 'site prefactor' and
%   'prefactor'; then one column per element (the changes dm in the numbers
%   of atoms, headers = element names) up to the first blank header, and,
%   after the blank column(s), one column per site type (the number of each
%   site the chargestate uses, headers = site names).
%   cs_degen_factor_elec = electronic x spin degeneracy.  The prefactor
%   columns are used only when they hold positive numbers for every
%   chargestate (otherwise the material setup computes the prefactors from
%   the site densities).
% Defects sheet: the header row is the row with 'Defect Names'; columns
%   'Defect Names', 'cs index lo', 'cs index hi' (else taken from the Defect
%   ID column of the chargestates), 'Defect / Complex Class' (a class that
%   contains 'complex' marks a complex) and 'Defect A', 'Defect B' (defect
%   index numbers of the constituents of a complex).
% Python twin: pykroger.io.defects_from_xlsx.
[header, row] = local_header_row(chargestate_cells, 'chargestate name', 'Chargestates');
names = local_lower(header);
column_name = local_column(names, 'chargestate name', true);
column_id = local_column(names, 'defect id', false);
column_q = local_column(names, 'charge', true);
column_E = local_column(names, 'dho', false);
column_elec = local_column(names, 'electronic degeneracy', false);
column_spin = local_column(names, 'spin degeneracy', false);
column_config = local_column(names, 'configurational degeneracy', false);
column_site_prefactor = local_column(names, 'site prefactor', true);
column_prefactor = local_column(names, 'prefactor', true);
known = [column_name, column_id, column_q, column_E, column_elec, column_spin, column_config, column_site_prefactor, column_prefactor];
known = known(known > 0);
required = [column_name, column_id, column_q, column_E];
if any(required == 0)
    error('defects_db_from_sheets: the Chargestates sheet needs the columns Chargestate Name, Defect ID, Charge and dHo')
end
% element columns, then (after blank columns) site columns
next = max(known) + 1;
element_columns = [];
while next <= numel(header) && ~local_blank(header{next})
    element_columns(end+1) = next;
    next = next + 1;
end
while next <= numel(header) && local_blank(header{next})
    next = next + 1;
end
site_columns = [];
while next <= numel(header) && ~local_blank(header{next})
    site_columns(end+1) = next;
    next = next + 1;
end
if isempty(element_columns)
    error('defects_db_from_sheets: no element columns after the degeneracy columns of the Chargestates sheet')
end
% chargestate rows: a name and a numeric charge
data_rows = [];
for r = row + 1:size(chargestate_cells, 1)
    hasName = ~local_blank(chargestate_cells{r, column_name});
    hasCharge = isnumeric(chargestate_cells{r, column_q}) && ~local_blank(chargestate_cells{r, column_q});
    if hasName && hasCharge
        data_rows(end+1) = r;
    end
end
ncs = numel(data_rows);
source.element_names = cellfun(@(h) strtrim(char(h)), header(element_columns), 'UniformOutput', false);
source.site_names = cellfun(@(h) strtrim(char(h)), header(site_columns), 'UniformOutput', false);
source.cs_names = cell(ncs, 1);
source.cs_q = zeros(ncs, 1);
source.cs_Eform = zeros(ncs, 1);
source.cs_dm = zeros(ncs, numel(element_columns));
source.cs_num_each_site = zeros(ncs, numel(site_columns));
elec = ones(ncs, 1);
spin = ones(ncs, 1);
config = ones(ncs, 1);
site_prefactor = NaN(ncs, 1);
prefactor = NaN(ncs, 1);
defect_id = zeros(ncs, 1);
for k = 1:ncs
    r = data_rows(k);
    source.cs_names{k} = strtrim(char(chargestate_cells{r, column_name}));
    source.cs_q(k) = local_number(chargestate_cells{r, column_q}, NaN);
    source.cs_Eform(k) = local_number(chargestate_cells{r, column_E}, NaN);
    defect_id(k) = local_number(chargestate_cells{r, column_id}, NaN);
    for m = 1:numel(element_columns)
        source.cs_dm(k, m) = local_number(chargestate_cells{r, element_columns(m)}, 0);
    end
    for m = 1:numel(site_columns)
        source.cs_num_each_site(k, m) = local_number(chargestate_cells{r, site_columns(m)}, 0);
    end
    if column_elec > 0
        elec(k) = local_number(chargestate_cells{r, column_elec}, 1);
    end
    if column_spin > 0
        spin(k) = local_number(chargestate_cells{r, column_spin}, 1);
    end
    if column_config > 0
        config(k) = local_number(chargestate_cells{r, column_config}, 1);
    end
    if column_site_prefactor > 0
        site_prefactor(k) = local_number(chargestate_cells{r, column_site_prefactor}, NaN);
    end
    if column_prefactor > 0
        prefactor(k) = local_number(chargestate_cells{r, column_prefactor}, NaN);
    end
end
incomplete = isnan(source.cs_q) | isnan(source.cs_Eform) | isnan(defect_id);
if any(incomplete)
    first = find(incomplete, 1);
    error('defects_db_from_sheets: %d chargestates have no charge, dHo or defect ID (first: %s); fill them in or delete their rows', sum(incomplete), source.cs_names{first})
end
source.cs_degen_factor_elec = elec.*spin;
source.cs_degen_factor_config = config;
if all(site_prefactor > 0)
    source.cs_site_prefactor = site_prefactor;
end
if all(prefactor > 0)
    source.cs_tot_prefactor = prefactor;
end

% defects
[dheader, drow] = local_header_row(defect_cells, 'defect names', 'Defects');
dnames = local_lower(dheader);
column_dname = local_column(dnames, 'defect names', true);
column_lo = local_column(dnames, 'cs index lo', false);
column_hi = local_column(dnames, 'cs index hi', false);
column_class = local_column(dnames, 'defect / complex class', false);
column_A = local_column(dnames, 'defect a', true);
column_B = local_column(dnames, 'defect b', true);
defect_rows = [];
for r = drow + 1:size(defect_cells, 1)
    if ~local_blank(defect_cells{r, column_dname})
        defect_rows(end+1) = r;
    end
end
ndef = numel(defect_rows);
source.defect_names = cell(ndef, 1);
source.cs_indices_lo = zeros(ndef, 1);
source.cs_indices_hi = zeros(ndef, 1);
source.defect_is_complex = false(ndef, 1);
constituent_index = zeros(ndef, 2);
for k = 1:ndef
    r = defect_rows(k);
    source.defect_names{k} = strtrim(char(defect_cells{r, column_dname}));
    members = find(defect_id == k);
    lo = NaN;
    hi = NaN;
    if column_lo > 0
        lo = local_number(defect_cells{r, column_lo}, NaN);
    end
    if column_hi > 0
        hi = local_number(defect_cells{r, column_hi}, NaN);
    end
    if isnan(lo) && ~isempty(members)
        lo = min(members);
    end
    if isnan(hi) && ~isempty(members)
        hi = max(members);
    end
    source.cs_indices_lo(k) = lo;
    source.cs_indices_hi(k) = hi;
    if column_class > 0
        class_text = defect_cells{r, column_class};
        if ischar(class_text)
            source.defect_is_complex(k) = ~isempty(strfind(lower(class_text), 'complex'));
        end
    end
    if column_A > 0
        constituent_index(k, 1) = local_number(defect_cells{r, column_A}, 0);
    end
    if column_B > 0
        constituent_index(k, 2) = local_number(defect_cells{r, column_B}, 0);
    end
end
if any(isnan(source.cs_indices_lo)) || any(isnan(source.cs_indices_hi))
    error('defects_db_from_sheets: a defect has no chargestates (cs index lo/hi or Defect ID)')
end
source.defect_constituents = repmat({''}, ndef, 2);
for k = find(source.defect_is_complex)'
    for m = 1:2
        index = constituent_index(k, m);
        if index >= 1 && index <= ndef
            source.defect_constituents{k, m} = source.defect_names{index};
        end
    end
end
end


function [header, row] = local_header_row(cells, first_header, sheet)
for row = 1:size(cells, 1)
    names = local_lower(cells(row, :));
    if any(strcmp(names, first_header))
        header = cells(row, :);
        return
    end
end
error('defects_db_from_sheets: no header row with ''%s'' in the %s sheet', first_header, sheet)
end


function names = local_lower(cells)
names = cell(size(cells));
for k = 1:numel(cells)
    value = cells{k};
    if ischar(value)
        names{k} = lower(strtrim(value));
    elseif isa(value, 'string') && ~ismissing(value)
        names{k} = lower(strtrim(char(value)));
    else
        names{k} = '';
    end
end
end


function column = local_column(names, header, exact)
column = 0;
for k = 1:numel(names)
    if exact
        isIt = strcmp(names{k}, header);
    else
        isIt = strncmp(names{k}, header, numel(header));
    end
    if isIt
        column = k;
        return
    end
end
end


function isBlank = local_blank(value)
isBlank = isempty(value);
if isBlank
    return
end
if isnumeric(value) || islogical(value)
    isBlank = all(isnan(double(value(:))));
elseif ischar(value)
    isBlank = isempty(strtrim(value));
elseif isa(value, 'missing')
    isBlank = true;
elseif isa(value, 'string')
    isBlank = ismissing(value) || strlength(strtrim(value)) == 0;
end
end


function v = local_number(value, default)
v = default;
if local_blank(value)
    return
end
if isnumeric(value) || islogical(value)
    v = double(value(1));
    return
end
if ischar(value) || isa(value, 'string')
    number = str2double(value);
    if ~isnan(number)
        v = number;
    end
end
end
