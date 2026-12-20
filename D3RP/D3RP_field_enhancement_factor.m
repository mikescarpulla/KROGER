function [forward, dforwardDleft, dforwardDright, left, right, backward, dbackwardDleft, dbackwardDright] = D3RP_field_enhancement_factor(setup, phi, x_cm, conditions, depthNodes)
% The factors of the forward (capture) and backward (emission) rates of the
% reactions of setup (D3RP_field_enhancement_setup.m) at the nodes
% (reactions x J), with the field at a node from its neighbours (central
% difference, one-sided at the ends), their derivatives with respect to phi
% at the left and right neighbour of each node (reactions x J), and the
% neighbour indices left, right (1 x J).  Hurkx: both factors 1 + Gamma(F)
% (D3RP_hurkx_gamma_with_depth.m).  Poole-Frenkel: the emission also times
% exp(dE/kT), dE = beta sqrt(F_eff) (D3RP_smooth_field.m; at most the depth of the level), and
% Gamma at the lowered depth.  depthNodes (optional, reactions x J, eV;
% D3RP_field_enhancement_depths.m) gives the depth at every node, else
% setup.depth_eV holds at every node.
% pyKROGER: pykroger.d3rp.trap_tunneling.field_enhancement_factors
if nargin < 5
    depthNodes = [];
end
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
forward = ones(count, J);
dforward = zeros(count, J);
backward = ones(count, J);
dbackward = zeros(count, J);
magnitude = abs(field);
fieldSign = sign(field);
hurkx = true(count, 1);
if isfield(setup, 'hurkx')
    hurkx = setup.hurkx;
end
pooleFrenkel = false(count, 1);
if isfield(setup, 'poole_frenkel')
    pooleFrenkel = setup.poole_frenkel;
end
for k = 1:count
    if isempty(depthNodes)
        depth = setup.depth_eV(k)*ones(1, J);
    else
        depth = depthNodes(k, :);
    end
    lowering = zeros(1, J);
    dlowering = zeros(1, J);
    if pooleFrenkel(k)
        % dE = beta sqrt(F_eff) (D3RP_smooth_field.m), at most the depth
        [effective, deffective] = D3RP_smooth_field(magnitude);
        root = sqrt(effective);
        lowering = setup.poole_frenkel_beta*root;
        below = lowering < depth & root > 0;
        dlowering(below) = setup.poole_frenkel_beta*deffective(below)./(2*root(below));
        lowering = min(lowering, max(depth, 0));
    end
    if hurkx(k)
        [gamma, dgamma, dgammaDdepth] = D3RP_hurkx_gamma_with_depth(depth - lowering, magnitude, setup.mass(k), kT);
        forward(k, :) = 1 + gamma;
        dforward(k, :) = dgamma - dgammaDdepth.*dlowering;
    end
    emission = exp(lowering/kT);
    backward(k, :) = forward(k, :).*emission;
    dbackward(k, :) = dforward(k, :).*emission + backward(k, :).*dlowering/kT;
end
dforwardDleft = dforward.*fieldSign.*dfieldDleft;
dforwardDright = dforward.*fieldSign.*dfieldDright;
dbackwardDleft = dbackward.*fieldSign.*dfieldDleft;
dbackwardDright = dbackward.*fieldSign.*dfieldDright;
end
