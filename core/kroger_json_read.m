function value = kroger_json_read(file)
% Reads a JSON file written by kroger_json_write.m (or pyKROGER, or by hand)
% into MATLAB values with jsondecode (MATLAB R2016b+, Octave 7+), then undoes
% the conversions JSON needs: the strings "NaN", "Inf" and "-Inf" become
% numbers, arrays that mix numbers with those strings become numeric
% vectors, arrays of equal-length numeric rows become matrices, and arrays
% of equal-length rows of text become 2D cell arrays (e.g. the
% reactant_names of a reaction database).  Objects become structs and
% arrays of objects with the same fields struct arrays (jsondecode).
% Numeric arrays come back as column vectors (a list) or matrices (a list of
% rows); a list of one row, [[a, b, c]], is a 1 x 3 row.
% Numbers are converted with str2double, which rounds correctly: before
% jsondecode every number outside the strings is marked as a string
% (jsondecode of Octave can be off by one unit in the last place for
% 17-digit numbers).
text = fileread(file);
stringPattern = '"(?:[^"\\]|\\.)*"';
[strings, others] = regexp(text, stringPattern, 'match', 'split');
for k = 1:numel(others)
    others{k} = regexprep(others{k}, '(-?\d+(\.\d+)?([eE][+-]?\d+)?)', '"@n@$1"');
end
parts = cell(1, numel(others) + numel(strings));
parts(1:2:end) = others;
parts(2:2:end) = strings;
value = local_fix(jsondecode([parts{:}]));
end


function v = local_fix(v)
if isstruct(v)
    for k = 1:numel(v)
        names = fieldnames(v(k));
        for f = 1:numel(names)
            v(k).(names{f}) = local_fix(v(k).(names{f}));
        end
    end
    return
end
if ischar(v)
    v = local_special(v);
    return
end
if ~iscell(v)
    return
end
for k = 1:numel(v)
    v{k} = local_fix(v{k});
end
if isempty(v)
    return
end
isScalarNumber = cellfun(@(e) (isnumeric(e) || islogical(e)) && numel(e) == 1, v);
if all(isScalarNumber(:))
    % [1, "Inf", 3]: numbers mixed with the special strings
    v = reshape(cell2mat(cellfun(@double, v(:), 'UniformOutput', false)), [], 1);
    return
end
isRowVector = cellfun(@(e) isnumeric(e) && isvector(e) && ~isempty(e), v);
if all(isRowVector(:))
    lengths = cellfun(@numel, v);
    if all(lengths(:) == lengths(1))
        % rows of a matrix
        rows = cellfun(@(e) reshape(double(e), 1, []), v(:), 'UniformOutput', false);
        v = vertcat(rows{:});
        return
    end
end
isTextRow = cellfun(@(e) iscell(e) && all(cellfun(@ischar, e(:))), v);
if all(isTextRow(:))
    lengths = cellfun(@numel, v);
    if all(lengths(:) == lengths(1))
        % rows of a 2D cell array of text
        rows = cellfun(@(e) reshape(e, 1, []), v(:), 'UniformOutput', false);
        v = vertcat(rows{:});
    end
end
end


function v = local_special(v)
isMarkedNumber = strncmp(v, '@n@', 3);
if isMarkedNumber
    v = str2double(v(4:end));
    return
end
switch v
    case 'NaN'
        v = NaN;
    case 'Inf'
        v = Inf;
    case '-Inf'
        v = -Inf;
end
end
