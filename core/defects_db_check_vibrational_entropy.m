function table = defects_db_check_vibrational_entropy(table, label)
% Checks one table of formation vibrational entropy vs temperature
% (core/defect_vibrational_TdS.m) and returns it as an n x 2 double array:
% column 1 T (K), positive and strictly increasing; column 2 dS_vib (units
% of kB).  [] (no table) is returned unchanged.  label names the
% chargestate in error messages.
isNone = isempty(table);
if isNone
    table = [];
    return
end
table = double(table);
isTwoColumns = ismatrix(table) && size(table, 2) == 2;
if ~isTwoColumns
    error('%s: the vibrational entropy table must be n x 2, [T (K), dS_vib (kB)]', label)
end
isFinite = all(isfinite(table(:)));
if ~isFinite
    error('%s: the vibrational entropy table must be finite', label)
end
T_table = table(:, 1);
isPositive = all(T_table > 0);
isIncreasing = all(diff(T_table) > 0);
if ~(isPositive && isIncreasing)
    error('%s: the temperatures of the vibrational entropy table must be positive and strictly increasing', label)
end
end
