function isSchottky = D3RP_is_schottky_contact(conditions, side)
% True when the contact at side ('left' or 'right') is pinned to a band edge
% (EFs_ref Ec or Ev, D3RP_surface_EF_reference.m).
% pyKROGER: pykroger.d3rp.thermionic_contact.is_schottky_side
isSchottky = false;
try
    reference = D3RP_surface_EF_reference(conditions, side);
catch
    return
end
isSchottky = any(strcmp(reference, {'Ec', 'Ev'}));
end
