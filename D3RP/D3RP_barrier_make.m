function barrier = D3RP_barrier_make(model, conditions, name)
% The description of one Schottky barrier ('left electron', 'left hole',
% 'right electron' or 'right hole'), shared by every barrier mechanism.
%
% A barrier is a band carrier facing a metal contact (left, x = 0, or right,
% x = L).  The mechanisms work in the barrier's own frame: positions run from
% the contact into the semiconductor (nm; at the right contact the nodes in
% reverse order), and energies run in the carrier's own direction from the
% metal Fermi level, energy in the frame = s (E - E_F(metal)) with s =
% model.car_sgn of the carrier (+1 electrons, -1 holes), so the barrier
% b = s (E_band - kT phi - E_F(metal)) is positive for both carriers.  Holes
% are electrons with the energies mirrored, the right contact is the left
% contact with x mirrored.  The carrier's constants: electrons
% schottky_tunneling_mass and schottky_richardson_A_cm2K2, holes
% schottky_tunneling_mass_hole and schottky_richardson_hole_A_cm2K2, both
% schottky_ifl_eps_r.  conditions.schottky_barriers lists the barriers
% (default 'left electron').
% Returns a struct: name, side, carrier, species (model species index),
% carrier_index (index into model.car_E / car_sgn), sign (s), charge (model.q
% of the species), direction (+1 left, -1 right: a frame flux away from the
% contact is a flux along +x times direction) and constants (mass, eps_r,
% richardson).
% pyKROGER: pykroger.d3rp.barrier.make_barrier
[side, carrier, ok] = D3RP_barrier_parse_name(name);
if ~ok
    error('D3RP:barrier', 'conditions.schottky_barriers: ''%s'' is not one of left electron, left hole, right electron, right hole', name);
end
if strcmp(carrier, 'electron')
    species = model.ie;
else
    species = model.ih;
end
carrierIndex = find(model.icar == species, 1);
barrier = struct();
barrier.name = [side, ' ', carrier];
barrier.side = side;
barrier.carrier = carrier;
barrier.species = species;
barrier.carrier_index = carrierIndex;
barrier.sign = double(model.car_sgn(carrierIndex));
barrier.charge = double(model.q(species));
if strcmp(side, 'left')
    barrier.direction = 1;
else
    barrier.direction = -1;
end
barrier.constants = D3RP_barrier_carrier_constants(conditions, carrier);
end
