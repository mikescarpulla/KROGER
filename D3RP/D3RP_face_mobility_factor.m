function [factor, dlnFactor] = D3RP_face_mobility_factor(saturation, dphi, h, kT)
% Factor mu(E)/mu0 at every face (rows: saturation.species, columns: faces)
% and its derivative d ln(factor)/d(dphi), dphi = phi_j+1 - phi_j (psi/kBT),
% h the face widths (cm), kT in eV (D3RP_velocity_saturation_inputs.m).
% pyKROGER: pykroger.d3rp.velocity_saturation.face_mobility_factor.
dphi = reshape(dphi, 1, []);
field = abs(dphi)*kT./reshape(h, 1, []);
ratio = (saturation.mobility.*field./saturation.vsat).^saturation.beta;
factor = (1 + ratio).^(-1./saturation.beta);
dlnFactor = zeros(size(ratio));
hasField = dphi ~= 0;
dlnFactor(:, hasField) = -ratio(:, hasField)./(1 + ratio(:, hasField))./dphi(hasField);
end
