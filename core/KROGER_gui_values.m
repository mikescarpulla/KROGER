function values = KROGER_gui_values(text, label, count)
% Reads the numbers typed into a field of a KROGER window: a number, a
% vector or a MATLAB expression (2100:-100:500, logspace(-8, 0, 5),
% [1e16 1e17 1e18]).  Returns a row vector.
%   label   what the field holds, used in the error messages
%           (e.g. 'Temperatures (K)')
%   count   'any'      at least one number (default)
%           'one'      exactly one number
%           'optional' any number of numbers; an empty field (or []) gives []
% A colon range that holds no numbers because its step points away from
% its end (e.g. 2100:100:500, which MATLAB evaluates to an empty vector)
% is reported together with the range that was probably meant
% (2100:-100:500).
if nargin < 2 || isempty(label)
    label = 'This field';
end
if nargin < 3 || isempty(count)
    count = 'any';
end
text = strtrim(char(text));
if isempty(text)
    if strcmp(count, 'optional')
        values = [];
        return
    end
    error('%s is empty: give a number, a vector or a MATLAB expression such as 2100:-100:500.', label)
end
[values, isRead] = str2num(text); %#ok<ST2NM>
if ~isRead || ~(isnumeric(values) || islogical(values))
    error('%s: cannot read "%s" as a number or vector (give a MATLAB expression such as 2100:-100:500 or logspace(-8, 0, 5)).', label, text)
end
if isempty(values)
    % an empty expression is an error unless the field is optional and [] was typed
    if strcmp(count, 'optional') && strcmp(regexprep(text, '\s', ''), '[]')
        values = [];
        return
    end
    error('%s', local_empty_message(text, label))
end
values = double(values(:)');
if ~isreal(values) || any(~isfinite(values))
    error('%s: "%s" gives values that are not finite real numbers.', label, text)
end
if strcmp(count, 'one') && numel(values) ~= 1
    error('%s needs one number, not "%s" (%d numbers).', label, text, numel(values))
end
end


function message = local_empty_message(text, label)
% why an expression gives no numbers: most often a colon range counting the wrong way
message = sprintf('%s: "%s" gives no numbers.', label, text);
inner = strtrim(text);
if numel(inner) > 1 && inner(1) == '[' && inner(end) == ']'
    inner = inner(2:end-1);
end
parts = strsplit(inner, ':');
numbers = str2double(strtrim(parts));
isRange = (numel(parts) == 2 || numel(parts) == 3) && ~any(isnan(numbers));
if ~isRange
    return
end
if numel(numbers) == 2
    first = numbers(1);
    last = numbers(2);
    if first > last
        message = sprintf('%s: the range %s is empty, because a range first:last counts up in steps of 1. To count down from %g to %g, give the step with a minus sign, e.g. %g:-1:%g or %g:-100:%g.', label, text, first, last, first, last, first, last);
    end
    return
end
first = numbers(1);
step = numbers(2);
last = numbers(3);
if step == 0
    message = sprintf('%s: the range %s is empty, because its step is zero.', label, text);
elseif sign(step) ~= sign(last - first)
    direction = 'up';
    if step < 0
        direction = 'down';
    end
    message = sprintf('%s: the range %s is empty, because its step (%g) counts %s, away from the end value %g. Did you mean %g:%g:%g?', label, text, step, direction, last, first, -step, last);
end
end
