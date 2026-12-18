function isOn = D3RP_thermionic_contact_on(conditions, side)
% True when conditions.schottky_thermionic_emission_contact is on at side
% ('left' or 'right'), or at either contact when side is not given
% (boundary conditions section of a problem; default false).  The switch is
% one true/false for both contacts, or a [left, right] pair of them (an
% interface file's contact transport writes the pair,
% D3RP_interface_conditions.m).  Where it is on, every band carrier at a
% Schottky contact (EFs_ref Ec or Ev at that side) exchanges with the metal
% by thermionic emission, D3RP_thermionic_contact_setup.m.
% pyKROGER: pykroger.d3rp.thermionic_contact.thermionic_contact_on
sides = D3RP_thermionic_contact_sides(conditions);
if nargin < 2
    isOn = any(sides);
elseif strcmp(side, 'left')
    isOn = sides(1);
else
    isOn = sides(2);
end
end
