function KROGER_loop_export(extracted, file_name)
% Saves a data set from KROGER_loop_extract.  The file type follows the
% extension of file_name:
%   .mat              the struct extracted
%   .txt, .dat, .csv  ASCII, tab separated (comma for .csv), with '%'
%                     header lines naming the data, the held values and the
%                     axes.  One axis: columns [axis value, data] (one data
%                     column per item when extracted.separate_items).  Two
%                     axes: a matrix whose first row holds the y values and
%                     whose first column holds the x values (one matrix per
%                     item, each after a '% item:' line, when separate).
%                     A histogram (fields bin_lower, bin_upper): columns
%                     [bin centre, lower edge, upper edge, data].
[~, ~, extension] = fileparts(file_name);
if strcmpi(extension, '.mat')
    save(file_name, 'extracted', '-v7');
    return
end
separator = sprintf('\t');
if strcmpi(extension, '.csv')
    separator = ',';
end
file_id = fopen(file_name, 'w');
if file_id < 0
    error('KROGER_loop_export: cannot open %s for writing', file_name)
end
fprintf(file_id, '%% %s (%s)\r\n', extracted.label, extracted.units);
for held_index = 1:numel(extracted.fixed_names)
    value = extracted.fixed_values{held_index};
    if ischar(value)
        fprintf(file_id, '%% held: %s = %s\r\n', extracted.fixed_names{held_index}, value);
    else
        fprintf(file_id, '%% held: %s = %.6g\r\n', extracted.fixed_names{held_index}, value);
    end
end
num_axes = numel(extracted.axis_names);
isSeparate = isfield(extracted, 'separate_items') && extracted.separate_items;
item_labels = {extracted.label};
if isSeparate
    item_labels = extracted.items;
end
num_items = numel(item_labels);
isHistogram = isfield(extracted, 'bin_lower') && num_axes == 1;
if isHistogram
    fprintf(file_id, '%% columns: %s (%s) of the bin centre, lower and upper bin edges%s%s\r\n', extracted.axis_names{1}, extracted.axis_units{1}, separator, strjoin(item_labels, separator));
    local_write_table(file_id, [extracted.axis_values{1}(:) extracted.bin_lower(:) extracted.bin_upper(:) reshape(extracted.data, [], num_items)], separator);
elseif num_axes == 1
    fprintf(file_id, '%% columns: %s (%s)%s%s\r\n', extracted.axis_names{1}, extracted.axis_units{1}, separator, strjoin(item_labels, separator));
    local_write_table(file_id, [extracted.axis_values{1}(:) reshape(extracted.data, [], num_items)], separator);
elseif num_axes == 2
    fprintf(file_id, '%% rows: %s (%s); columns: %s (%s); first row = %s values, first column = %s values\r\n', extracted.axis_names{1}, extracted.axis_units{1}, extracted.axis_names{2}, extracted.axis_units{2}, extracted.axis_names{2}, extracted.axis_names{1});
    for item_index = 1:num_items
        if isSeparate
            fprintf(file_id, '%% item: %s\r\n', item_labels{item_index});
        end
        table_out = [NaN extracted.axis_values{2}(:)'; extracted.axis_values{1}(:) extracted.data(:, :, item_index)];
        local_write_table(file_id, table_out, separator);
    end
else
    fclose(file_id);
    error('KROGER_loop_export: ASCII export needs one or two axes; save higher-dimensional data as .mat')
end
fclose(file_id);
end


function local_write_table(file_id, table_out, separator)
for row = 1:size(table_out, 1)
    row_text = sprintf(['%.8g' separator], table_out(row, :));
    fprintf(file_id, '%s\r\n', row_text(1:end-numel(separator)));
end
end
