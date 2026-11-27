function grouping = defect_groups_from_patterns(defects, group_names, name_patterns)
% Builds a defect grouping (the format of group_defects and KROGER's
% grouping files) from regular expressions on the defect names:
% group k holds every defect whose name matches name_patterns{k}.
% Example (Ga2O3): isolated Ga vacancies of every site and the
% V_Ga-V_O complexes as two groups:
%   grouping = defect_groups_from_patterns(defects, {'V_Ga', 'V_Ga-V_O'}, ...
%       {'^V_\{Ga[^-]*$', '^V_\{Ga.*-.*V_\{O'});
names = cellstr(defects.defect_names);
num_groups = numel(group_names);
members = cell(num_groups, 1);
for group_index = 1:num_groups
    members{group_index} = find(~cellfun(@isempty, regexp(names, name_patterns{group_index}, 'once')));
    if isempty(members{group_index})
        warning('defect_groups_from_patterns: no defect matches the pattern for group %s', group_names{group_index})
    end
end
max_members = max(cellfun(@numel, members));
grouping.group_together_columns = zeros(num_groups, max(max_members, 1));
for group_index = 1:num_groups
    grouping.group_together_columns(group_index, 1:numel(members{group_index})) = members{group_index}(:)';
end
grouping.group_names = group_names(:);
grouping.num_groups = num_groups;
end
