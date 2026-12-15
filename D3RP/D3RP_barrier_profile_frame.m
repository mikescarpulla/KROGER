function [x_um, band, ok] = D3RP_barrier_profile_frame(barrier, profile, conditions, E_ref)
% Positions (um, from the contact) and band (eV, frame) of one stored profile
% (D3RP_postprocess.m: x_um, EC, EV on the bands' scale) for post-processing;
% ok is false where the contact's surface Fermi level is not pinned to a band
% edge (conditions.EFs_ref Ec or Ev).  The metal Fermi level of the left
% contact is E_ref; at the right contact it is the pinned surface Fermi level
% of the last node (EC - EFs_right_eV or EV + EFs_right_eV).
% pyKROGER: pykroger.d3rp.barrier.profile_frame
x_um = [];
band = [];
reference = D3RP_surface_EF_reference(conditions, barrier.side);
ok = any(strcmp(reference, {'Ec', 'Ev'}));
if ~ok
    return
end
EC = reshape(profile.EC, 1, []);
EV = reshape(profile.EV, 1, []);
x = reshape(profile.x_um, 1, []);
if strcmp(barrier.side, 'left')
    metalEF = E_ref;
elseif strcmp(reference, 'Ec')
    metalEF = EC(end) - conditions.EFs_right_eV;
else
    metalEF = EV(end) + conditions.EFs_right_eV;
end
if strcmp(barrier.carrier, 'electron')
    edge = EC;
else
    edge = EV;
end
band = barrier.sign*(edge - metalEF);
x_um = x;
if strcmp(barrier.side, 'right')
    x_um = x(end) - fliplr(x);
    band = fliplr(band);
end
end
