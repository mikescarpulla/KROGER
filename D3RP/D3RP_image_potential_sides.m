function sides = D3RP_image_potential_sides(conditions, symmetric)
% The contacts ('left', 'right') whose metal makes images: the Schottky
% contacts (EFs_ref Ec or Ev), the right one only when the mesh has both faces.
% Python twin: pyKROGER/src/pykroger/d3rp/image_potential.py (image_sides).
sides = {};
if D3RP_is_schottky_contact(conditions, 'left')
    sides{end + 1} = 'left';
end
if ~symmetric && D3RP_is_schottky_contact(conditions, 'right')
    sides{end + 1} = 'right';
end
end
