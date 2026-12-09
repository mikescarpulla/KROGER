function reference = D3RP_surface_EF_reference(conditions, side)
% Reference of the surface Fermi level at one side ('left' or 'right'):
% conditions.EFs_ref is 'Ec', 'Ev' or 'bulk' for both surfaces, or a {left,
% right} pair (e.g. {'Ev', 'bulk'}: left pinned EFs_left_eV above Ev, right
% ohmic).  'equilibrium' (symmetric half wafer only): the surface Fermi level
% is not pinned; it is solved at every time step from equilibrium of the
% surface with the ambient and zero field at the surface (no surface states or
% surface charge), and the initial state is uniform up to the surface.
reference = conditions.EFs_ref;
if ischar(reference)
    return
end
if numel(reference) ~= 2
    error('conditions.EFs_ref must be one reference or a {left, right} pair')
end
isLeft = strcmp(side, 'left');
if isLeft
    reference = reference{1};
else
    reference = reference{2};
end
end
