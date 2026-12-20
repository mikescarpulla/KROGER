function [factor, dlnInner, dlnSurface] = D3RP_image_force_factor(bc, phiSurface, phiInner, h, kT)
% Image-force lowering of the Robin velocities of one contact
% (D3RP_thermionic_contact_setup.m).  bc.image_force_charge (Ns x 1, the
% carrier charge of the species with a thermionic contact, 0 for the others)
% and bc.image_force_coefficient_eV; phi = psi/kT at the contact node and
% the next node, h the first cell (cm).  Returns Ns x 1 factor = exp(dphi/kT)
% (1 where the charge is 0) and d ln(factor)/d phiInner, d ln(factor)/d phiSurface.
% The field F = -charge*kT*(phiInner - phiSurface)/h (V/cm) counts when it
% gives the carrier a barrier maximum at the metal, smoothly cut off below
% 1 V/cm: F+ = (F + sqrt(F^2 + F0^2))/2, dphi = coefficient*sqrt(F+).
% For F < 0 F+ is computed as F0^2/(2 (sqrt(F^2 + F0^2) - F)): the sum
% cancels to 0 in floating point once |F| is above ~1e8 F0 (a field that
% pushes the carrier into the metal), and the derivative was then 0/0.
% pyKROGER: pykroger.d3rp.thermionic_contact.image_force_factor
fieldFloor = 1;
charge = bc.image_force_charge(:);
field = -charge*kT*(phiInner - phiSurface)/h;
root = sqrt(field.^2 + fieldFloor^2);
positiveField = 0.5*(field + root);
negative = field < 0;
positiveField(negative) = 0.5*fieldFloor^2./(root(negative) - field(negative));
scale = bc.image_force_coefficient_eV/kT;
lnFactor = scale*sqrt(positiveField);
% d ln(factor)/dF = scale (1 + F/root)/(4 sqrt(F+)) = scale sqrt(F+)/(2 root)
dlnDfield = scale*0.5*sqrt(positiveField)./root;
inactive = charge == 0;
lnFactor(inactive) = 0;
dlnDfield(inactive) = 0;
dfieldDphiInner = -charge*kT/h;
factor = exp(lnFactor);
dlnInner = dlnDfield.*dfieldDphiInner;
dlnSurface = -dlnInner;
end
