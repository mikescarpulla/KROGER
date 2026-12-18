function sides = D3RP_thermionic_contact_sides(conditions)
% [left, right]: whether conditions.schottky_thermionic_emission_contact is
% on at each contact (one true/false for both, or a [left, right] pair).
% pyKROGER: pykroger.d3rp.thermionic_contact.thermionic_contact_sides
sides = [false, false];
if ~isfield(conditions, 'schottky_thermionic_emission_contact')
    return
end
value = conditions.schottky_thermionic_emission_contact;
if ~(islogical(value) || isnumeric(value))
    return
end
value = logical(value(:)');
if numel(value) == 1
    sides = [value, value];
elseif numel(value) == 2
    sides = value;
end
end
