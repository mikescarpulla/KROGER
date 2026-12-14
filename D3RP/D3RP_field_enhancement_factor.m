function [factor, dfactorDleft, dfactorDright, left, right] = D3RP_field_enhancement_factor(setup, phi, x_cm, conditions)
% 1 + Gamma (reactions x J) of the reactions of setup
% (D3RP_field_enhancement_setup.m) at the nodes, with the field at a node
% from its neighbours (central difference, one-sided at the ends), and its
% derivatives with respect to phi at the left and right neighbour of each
% node (reactions x J), with the neighbour indices left, right (1 x J).
% pyKROGER: pykroger.d3rp.trap_tunneling.field_enhancement_factors
kT = conditions.kB*conditions.T_anneal;
phi = reshape(phi, 1, []);
x = reshape(x_cm, 1, []);
J = numel(phi);
left = max((1:J) - 1, 1);
right = min((1:J) + 1, J);
span = x(right) - x(left);
field = -kT*(phi(right) - phi(left))./span;
dfieldDright = -kT./span;
dfieldDleft = kT./span;
count = numel(setup.reactions);
factor = ones(count, J);
dfactorDleft = zeros(count, J);
dfactorDright = zeros(count, J);
fieldSign = sign(field);
for k = 1:count
    [gamma, dgamma] = D3RP_hurkx_gamma(setup.depth_eV(k), field, setup.mass(k), kT);
    factor(k, :) = 1 + gamma;
    dfactorDleft(k, :) = dgamma.*fieldSign.*dfieldDleft;
    dfactorDright(k, :) = dgamma.*fieldSign.*dfieldDright;
end
end
