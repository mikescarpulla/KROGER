function extracted = KROGER_loop_extract(results, stage, table, items, axis_dimensions, fixed_indices)
% Reduces KROGER loop results (KROGER_loop_calculation) to a 1D, 2D or
% higher-dimensional data set.
%   stage            'equilibrium' or 'fullquench'
%   table            'cs', 'defects', 'groups', 'carriers' or 'elements'
%   items            item number(s) in the table, or name(s) (e.g. 'V_Ga'
%                    in groups, 'n' in carriers); several items are summed
%   axis_dimensions  dimensions kept as axes, numbered as in
%                    results.dimension_names: 1 = T, 2 = first loop
%                    variable, 3 = second, ...  One axis gives a curve,
%                    two a surface (in the order given: x, then y)
%   fixed_indices    index of the value at which every other dimension is
%                    held, one entry per dimension (entries of the axis
%                    dimensions are ignored); default 1 for each
% extracted:
%   data             array of size [numel(axis 1 values), numel(axis 2 values), ...]
%   axis_names, axis_units, axis_values   of the kept dimensions
%   fixed_names, fixed_values             the held dimensions and their values
%   label            what the data is (e.g. 'equilibrium groups V_Ga')
%   units            units of the data
table_data = results.(stage).(table);
item_names = results.item_names.(table);
if ischar(items) || iscell(items)
    items = cellstr(items);
    item_numbers = zeros(1, numel(items));
    for item_index = 1:numel(items)
        match = find(strcmp(item_names, items{item_index}));
        if isempty(match)
            error('KROGER_loop_extract: no item %s in table %s', items{item_index}, table)
        end
        item_numbers(item_index) = match(1);
    end
else
    item_numbers = items;
end
dimension_names = results.dimension_names;
num_dimensions = numel(dimension_names);
dimension_values = [{results.T} results.loop_values];
dimension_units = [{'K'} results.loop_units];
if nargin < 6 || isempty(fixed_indices)
    fixed_indices = ones(1, num_dimensions);
end
% sum the items and drop the item index: size [num_T, num_X, num_Y, ...]
summed = sum(table_data(:, item_numbers, :), 2);
dimension_sizes = cellfun(@numel, dimension_values);
summed = reshape(summed, [dimension_sizes 1]);
% hold every non-axis dimension at its fixed index
subscripts = cell(1, num_dimensions);
for dimension = 1:num_dimensions
    subscripts{dimension} = fixed_indices(dimension);
end
for axis_index = 1:numel(axis_dimensions)
    subscripts{axis_dimensions(axis_index)} = ':';
end
reduced = summed(subscripts{:});
other_dimensions = setdiff(1:num_dimensions, axis_dimensions, 'stable');
reduced = permute(reduced, [axis_dimensions other_dimensions]);
kept_sizes = dimension_sizes(axis_dimensions);
extracted.data = reshape(reduced, [kept_sizes 1]);
extracted.axis_names = dimension_names(axis_dimensions);
extracted.axis_units = dimension_units(axis_dimensions);
extracted.axis_values = dimension_values(axis_dimensions);
held = setdiff(1:num_dimensions, axis_dimensions, 'stable');
extracted.fixed_names = dimension_names(held);
extracted.fixed_values = cell(1, numel(held));
for held_index = 1:numel(held)
    values = dimension_values{held(held_index)};
    extracted.fixed_values{held_index} = values(fixed_indices(held(held_index)));
end
extracted.items = item_names(item_numbers);
extracted.label = sprintf('%s %s %s', stage, table, strjoin(item_names(item_numbers), ' + '));
extracted.units = results.item_units.(table);
end
