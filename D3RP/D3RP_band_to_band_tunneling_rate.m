function [U, dUdn, dUdp, left, right, dUdleft, dUdright] = D3RP_band_to_band_tunneling_rate(setup, phi, x_cm, c, ni2, kT)
% The net recombination rate U (1 x J) of the band-to-band tunneling at the
% nodes (D3RP_band_to_band_tunneling_setup.m) and its derivatives with
% respect to n, p and phi at the neighbours left, right (1 x J) whose
% potentials set the field at each node (central difference, one-sided at
% the ends).  ni2 (1 x J) is n_i^2.
% pyKROGER: pykroger.d3rp.band_to_band_tunneling.band_to_band_tunneling_rate
smallestField = 1;
phi = reshape(phi, 1, []);
x = reshape(x_cm, 1, []);
J = numel(phi);
left = max((1:J) - 1, 1);
right = min((1:J) + 1, J);
span = x(right) - x(left);
field = -kT*(phi(right) - phi(left))./span;
dfieldDright = -kT./span;
dfieldDleft = kT./span;
magnitude = abs(field);
fieldSign = sign(field);
on = magnitude > smallestField;
tunneling = zeros(1, J);
dtunneling = zeros(1, J);
F = magnitude(on);
tunneling(on) = setup.prefactor*F.^setup.power.*exp(-setup.field_V_cm./F);
dtunneling(on) = tunneling(on).*(setup.power./F + setup.field_V_cm./F.^2);
n = c(setup.electron, :);
p = c(setup.hole, :);
ni2 = reshape(ni2, 1, []);
ni = sqrt(max(ni2, 0));
denominator = (n + ni).*(p + ni);
D = (n.*p - ni2)./max(denominator, 1e-300);
U = tunneling.*D;
dUdn = tunneling.*ni./max((n + ni).^2, 1e-300);
dUdp = tunneling.*ni./max((p + ni).^2, 1e-300);
dUdleft = dtunneling.*D.*fieldSign.*dfieldDleft;
dUdright = dtunneling.*D.*fieldSign.*dfieldDright;
end
