function isPresent = KROGER_elements_in_defects(defects, excluded_defect_names)
% The elements that occur in the defects a problem includes: a defect
% database can list elements whose defects are all left out (e.g. Si, H,
% Fe, ... of the Ga2O3 Varley database when only native and Sn defects are
% included).  Returns a logical row, one per element of defects.element_names.
names = cellstr(defects.defect_names);
isIncluded = ~ismember(names(:), excluded_defect_names);
isPresent = false(1, defects.num_elements);
for defect_index = find(isIncluded)'
    chargestates = defects.cs_indices_lo(defect_index):defects.cs_indices_hi(defect_index);
    isPresent = isPresent | any(defects.cs_dm(chargestates, :) ~= 0, 1);
end
end
