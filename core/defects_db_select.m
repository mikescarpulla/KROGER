function out = defects_db_select(defects, defect_names)
% A defect database with only the named defects (in the given order) and
% their charge states: every per-charge-state field (cs_*) and per-defect
% field (defect*) is subset and cs_indices_lo, cs_indices_hi, num_cs and
% num_defects are rebuilt.  defect_names: a cell of names or defect indices.
% Python twin: pyKROGER/src/pykroger/defects_db.py (defects_db_select).
if iscell(defect_names) || ischar(defect_names)
    defect_names = cellstr(defect_names);
    indices = zeros(1, numel(defect_names));
    for k = 1:numel(defect_names)
        index = find(strcmp(defects.defect_names, defect_names{k}), 1);
        if isempty(index)
            error('defects_db_select: %s is not a defect of the database', defect_names{k})
        end
        indices(k) = index;
    end
else
    indices = reshape(defect_names, 1, []);
end
cs_rows = [];
counts = zeros(numel(indices), 1);
for k = 1:numel(indices)
    rows = defects.cs_indices_lo(indices(k)):defects.cs_indices_hi(indices(k));
    cs_rows = [cs_rows, rows];
    counts(k) = numel(rows);
end
out = defects;
fields = fieldnames(defects);
for k = 1:numel(fields)
    field = fields{k};
    if any(strcmp(field, {'cs_indices_lo', 'cs_indices_hi'}))
        continue
    end
    value = defects.(field);
    isPerState = strncmp(field, 'cs_', 3) && size(value, 1) == defects.num_cs;
    isPerDefect = strncmp(field, 'defect', 6) && size(value, 1) == defects.num_defects;
    if isPerState
        out.(field) = value(cs_rows, :);
    elseif isPerDefect
        out.(field) = value(indices, :);
    end
end
out.cs_indices_lo = cumsum([1; counts(1:end-1)]);
out.cs_indices_hi = out.cs_indices_lo + counts - 1;
out.num_defects = numel(indices);
out.num_cs = numel(cs_rows);
end
