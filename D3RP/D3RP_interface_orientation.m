function orientation = D3RP_interface_orientation(interface, front, back, boundary, count)
% +1 when the interface is placed as its file reads ({front side, back
% side}), -1 when reversed; an error when its materials are not those of
% the layers (at a contact, the semiconductor side).
pair = interface.materials;
label = sprintf('the interface %s', char(interface.name));
if boundary == 0
    if strcmp(pair{2}, back)
        orientation = 1;
    elseif strcmp(pair{1}, back)
        orientation = -1;
    else
        error('%s is placed at the front contact on %s, and its materials are %s and %s', label, back, pair{1}, pair{2})
    end
    return
end
if boundary == count
    if strcmp(pair{1}, front)
        orientation = 1;
    elseif strcmp(pair{2}, front)
        orientation = -1;
    else
        error('%s is placed at the back face on %s, and its materials are %s and %s', label, front, pair{1}, pair{2})
    end
    return
end
if strcmp(pair{1}, front) && strcmp(pair{2}, back)
    orientation = 1;
elseif strcmp(pair{1}, back) && strcmp(pair{2}, front)
    orientation = -1;
else
    error('%s (%s / %s) is placed between layers of %s and %s', label, pair{1}, pair{2}, front, back)
end
end
