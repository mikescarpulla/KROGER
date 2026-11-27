function grouped = group_defects(defect_concentrations, grouping)
% Sums defect concentrations into groups (e.g. all flavors of V_Ga), in the
% format of KROGER's grouping files (e.g. Ga2O3/Ga2O3_grouping_defects.mat):
%   grouping.group_together_columns  num_groups x max_members, the defect
%                                    numbers (columns of the defect database)
%                                    of each group, padded with zeros
%   grouping.group_names             names of the groups
% defect_concentrations: rows x num_defects (e.g. one row per temperature).
% grouped: rows x num_groups.
num_groups = size(grouping.group_together_columns, 1);
grouped = zeros(size(defect_concentrations, 1), num_groups);
for group_index = 1:num_groups
    members = grouping.group_together_columns(group_index, :);
    members = members(members > 0);
    grouped(:, group_index) = sum(defect_concentrations(:, members), 2);
end
end
