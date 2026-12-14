function isOn = D3RP_thermionic_contact_on(conditions)
% True when conditions.schottky_thermionic_emission_contact is set true
% (boundary conditions section of a problem; default false).  Then every band
% carrier at a Schottky contact (EFs_ref Ec or Ev at that side) exchanges with
% the metal by thermionic emission, D3RP_thermionic_contact_setup.m.
% pyKROGER: pykroger.d3rp.thermionic_contact.thermionic_contact_on
isOn = false;
if ~isfield(conditions, 'schottky_thermionic_emission_contact')
    return
end
value = conditions.schottky_thermionic_emission_contact;
if numel(value) ~= 1
    return
end
if ~(islogical(value) || isnumeric(value))
    return
end
isOn = logical(value);
end
