function kroger_json_write(file, value, matrix_fields)
% Writes value (a struct, usually) to file as plain-text, human-editable
% JSON in the layout shared by KROGER (MATLAB) and pyKROGER: two-space
% indentation, one object field per line, numeric vectors on one line (ten
% numbers per line when longer), matrices one row per line.  Read it back
% with kroger_json_read.m (or pyKROGER's pykroger.io).
% Conversions: struct -> object (struct array -> array of objects), char ->
% string, cell of text -> array of strings (a 2D cell -> array of rows),
% other cells -> arrays, numeric and logical arrays -> arrays of numbers
% (true/false), NaN -> "NaN", Inf -> "Inf", -Inf -> "-Inf" (JSON has no
% such numbers), function handles -> their text.  Numbers are written with
% the fewest digits (15 to 17) that give back the same double.
% matrix_fields (optional): names of fields that are always written as a
% matrix (array of rows), even with a single row or column, so that a
% database with one chargestate or one reaction keeps its matrix shapes
% (e.g. {'cs_dm', 'reactants'}).
if nargin < 3
    matrix_fields = {};
end
text = local_value(value, '', matrix_fields, false);
handle = fopen(file, 'w', 'n', 'UTF-8');
if handle < 0
    error('kroger_json_write: cannot open %s for writing', file)
end
fprintf(handle, '%s\n', text);
fclose(handle);
end


function text = local_value(value, indent, matrix_fields, asMatrix)
inner = [indent, '  '];
if isstruct(value)
    if numel(value) == 1
        text = local_object(value, indent, matrix_fields);
        return
    end
    if isempty(value)
        text = '[]';
        return
    end
    items = cell(1, numel(value));
    for k = 1:numel(value)
        items{k} = [inner, local_object(value(k), inner, matrix_fields)];
    end
    text = ['[', sprintf('\n'), strjoin(items, sprintf(',\n')), sprintf('\n'), indent, ']'];
    return
end
if ischar(value)
    text = local_string(value);
    return
end
if isa(value, 'function_handle')
    text = local_string(func2str(value));
    return
end
if iscell(value)
    text = local_cell(value, indent, matrix_fields, asMatrix);
    return
end
if isnumeric(value) || islogical(value)
    text = local_numeric(value, indent, asMatrix);
    return
end
if isa(value, 'string')
    text = local_cell(cellstr(value), indent, matrix_fields, asMatrix);
    return
end
error('kroger_json_write: cannot write a value of class %s', class(value))
end


function text = local_object(value, indent, matrix_fields)
names = fieldnames(value);
if isempty(names)
    text = '{}';
    return
end
inner = [indent, '  '];
lines = cell(1, numel(names));
for k = 1:numel(names)
    name = names{k};
    asMatrix = any(strcmp(matrix_fields, name));
    lines{k} = [inner, local_string(name), ': ', local_value(value.(name), inner, matrix_fields, asMatrix)];
end
text = ['{', sprintf('\n'), strjoin(lines, sprintf(',\n')), sprintf('\n'), indent, '}'];
end


function text = local_cell(value, indent, matrix_fields, asMatrix)
if isempty(value)
    text = '[]';
    return
end
inner = [indent, '  '];
isText = all(cellfun(@ischar, value(:)));
isRows = ndims(value) == 2 && (asMatrix || (size(value, 1) > 1 && size(value, 2) > 1));
if isRows
    rows = cell(1, size(value, 1));
    for r = 1:size(value, 1)
        rows{r} = [inner, local_cell(value(r, :), inner, matrix_fields, false)];
    end
    text = ['[', sprintf('\n'), strjoin(rows, sprintf(',\n')), sprintf('\n'), indent, ']'];
    return
end
if isText
    items = cellfun(@local_string, value(:)', 'UniformOutput', false);
    oneLine = ['[', strjoin(items, ', '), ']'];
    if numel(oneLine) <= 100
        text = oneLine;
        return
    end
    text = ['[', sprintf('\n'), inner, strjoin(items, [sprintf(',\n'), inner]), sprintf('\n'), indent, ']'];
    return
end
items = cell(1, numel(value));
for k = 1:numel(value)
    items{k} = [inner, local_value(value{k}, inner, matrix_fields, false)];
end
text = ['[', sprintf('\n'), strjoin(items, sprintf(',\n')), sprintf('\n'), indent, ']'];
end


function text = local_numeric(value, indent, asMatrix)
if ndims(value) > 2
    error('kroger_json_write: arrays with more than two dimensions are not supported')
end
if isempty(value)
    text = '[]';
    return
end
isMatrix = asMatrix || (size(value, 1) > 1 && size(value, 2) > 1);
if isMatrix
    inner = [indent, '  '];
    rows = cell(1, size(value, 1));
    for r = 1:size(value, 1)
        rows{r} = [inner, '[', local_numbers(value(r, :), ', '), ']'];
    end
    text = ['[', sprintf('\n'), strjoin(rows, sprintf(',\n')), sprintf('\n'), indent, ']'];
    return
end
if numel(value) == 1
    text = local_numbers(value, '');
    return
end
items = local_number_list(value(:)');
if numel(items) <= 10
    text = ['[', strjoin(items, ', '), ']'];
    return
end
inner = [indent, '  '];
lines = {};
for first = 1:10:numel(items)
    last = min(first + 9, numel(items));
    lines{end+1} = [inner, strjoin(items(first:last), ', ')];
end
text = ['[', sprintf('\n'), strjoin(lines, sprintf(',\n')), sprintf('\n'), indent, ']'];
end


function text = local_numbers(values, separator)
text = strjoin(local_number_list(values), separator);
end


function items = local_number_list(values)
items = cell(1, numel(values));
isLogical = islogical(values);
for k = 1:numel(values)
    v = values(k);
    if isLogical
        if v
            items{k} = 'true';
        else
            items{k} = 'false';
        end
        continue
    end
    v = double(v);
    if isnan(v)
        items{k} = '"NaN"';
    elseif isinf(v) && v > 0
        items{k} = '"Inf"';
    elseif isinf(v)
        items{k} = '"-Inf"';
    else
        items{k} = local_shortest(v);
    end
end
end


function text = local_shortest(v)
% fewest significant digits (15 to 17) that give back the same double
for digits = 15:17
    text = sprintf('%.*g', digits, v);
    if str2double(text) == v
        return
    end
end
end


function text = local_string(s)
s = char(s);
s = strrep(s, '\', '\\');
s = strrep(s, '"', '\"');
s = strrep(s, sprintf('\n'), '\n');
s = strrep(s, sprintf('\r'), '\r');
s = strrep(s, sprintf('\t'), '\t');
codes = double(s);
isControl = codes < 32;
if any(isControl)
    parts = cell(1, numel(s));
    for k = 1:numel(s)
        if isControl(k)
            parts{k} = sprintf('\\u%04x', codes(k));
        else
            parts{k} = s(k);
        end
    end
    s = [parts{:}];
end
text = ['"', s, '"'];
end
