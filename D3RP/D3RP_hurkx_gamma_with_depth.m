function [gamma, dgamma, dgammaDdepth] = D3RP_hurkx_gamma_with_depth(depth_eV, field_V_cm, mass, kT)
% The Hurkx field enhancement Gamma (D3RP_hurkx_gamma.m) for a level depth
% that may differ from node to node, with dGamma/dF (per V/cm) and
% dGamma/d depth (per eV):
%   Gamma = int_0^{dE/kT} exp(u - K u^{3/2}) du,
%   K = (4/3) sqrt(2 m (kT)^3)/(q hbar |F|),
%   dGamma/d dE = exp(U - K U^{3/2})/kT, U = dE/kT
%   depth_eV    dE (eV): one value, or one per field
%   field_V_cm  the fields (V/cm, any shape; they enter as F_eff,
%               D3RP_smooth_field.m; Gamma = 0 at dE <= 0)
%   mass        the tunneling mass / m0
%   kT          eV
% The integrand exp(u - K u^{3/2}) peaks at u = (2/(3K))^2, or at the upper
% end when that is beyond it.  The integral is 8 panels of 16-point
% Gauss-Legendre with ends at -30, -12, -6, -3, 0, 3, 6, 12, 30 widths from
% that maximum (cut to [0, dE/kT]), in v = sqrt(u) so that the u^{3/2} at
% u = 0 does not slow it; the width is the larger of 1/sqrt(9 K^2/8) (the
% curvature at a peak) and K^(-2/3) (the fall exp(-K u^{3/2}) at high K),
% or 1/slope where the integrand still rises at the upper end.  Relative
% error below 1e-13 (the former 1600-interval Simpson rule over the whole
% range was good to 2e-7 and took most of the run time).
% pyKROGER: pykroger.d3rp.trap_tunneling.hurkx_gamma_with_depth
si = D3RP_si_constants();
charge = si.elementary_charge_C;
hbar = si.reduced_planck_J_s;
electron_mass = si.electron_mass_kg;
panelEnds = [-30, -12, -6, -3, 0, 3, 6, 12, 30];
positiveNodes = [0.09501250983763744, 0.2816035507792589, 0.45801677765722737, 0.6178762444026438, 0.755404408355003, 0.8656312023878318, 0.9445750230732326, 0.9894009349916499];
positiveWeights = [0.18945061045506864, 0.18260341504492364, 0.16915651939500265, 0.1495959888165767, 0.12462897125553407, 0.0951585116824926, 0.062253523938647456, 0.027152459411754176];
gaussNodes = [-fliplr(positiveNodes), positiveNodes];
gaussWeights = [fliplr(positiveWeights), positiveWeights];
[field, dfield] = D3RP_smooth_field(reshape(field_V_cm, 1, []));
depth = reshape(depth_eV, 1, []);
if isscalar(depth)
    depth = depth*ones(size(field));
end
gamma = zeros(size(field));
dgamma = zeros(size(field));
dgammaDdepth = zeros(size(field));
% Gamma ~ (F_eff)^(2/3) below 1e-30 V/cm: zero there
on = field > 1e-30 & depth > 0;
if any(on)
    upper = depth(on)/kT;
    kTJoule = kT*charge;
    K = 4/3*sqrt(2*mass*electron_mass*kTJoule^3)./(charge*hbar*field(on)*100);
    peak = (2./(3*K)).^2;
    width = max(1./(sqrt(1.125)*K), K.^(-2/3));
    atEnd = peak >= upper;
    centre = peak;
    centre(atEnd) = upper(atEnd);
    slope = 1 - 1.5*K.*sqrt(upper);
    rising = atEnd & slope > 0;
    width(rising) = min(width(rising), 1./max(slope(rising), 1e-300));
    nOn = numel(upper);
    ends = centre(:) + width(:)*panelEnds;
    ends = sqrt(min(max(ends, 0), repmat(upper(:), 1, numel(panelEnds))));
    half = 0.5*(ends(:, 2:end) - ends(:, 1:end-1));
    middle = 0.5*(ends(:, 2:end) + ends(:, 1:end-1));
    nPanels = size(half, 2);
    nNodes = numel(gaussNodes);
    halfAll = repmat(reshape(half, nOn, nPanels, 1), [1, 1, nNodes]);
    v = repmat(reshape(middle, nOn, nPanels, 1), [1, 1, nNodes]) + halfAll.*repmat(reshape(gaussNodes, 1, 1, nNodes), [nOn, nPanels, 1]);
    u = v.*v;
    weights = 2*v.*halfAll.*repmat(reshape(gaussWeights, 1, 1, nNodes), [nOn, nPanels, 1]);
    KAll = repmat(K(:), [1, nPanels, nNodes]);
    integrand = exp(u - KAll.*u.*v);
    gamma(on) = reshape(sum(sum(integrand.*weights, 3), 2), 1, []);
    dgamma(on) = (K./field(on)).*reshape(sum(sum(integrand.*u.*v.*weights, 3), 2), 1, []).*dfield(on);
    dgammaDdepth(on) = exp(upper - K.*upper.^1.5)/kT;
end
gamma = reshape(gamma, size(field_V_cm));
dgamma = reshape(dgamma, size(field_V_cm));
dgammaDdepth = reshape(dgammaDdepth, size(field_V_cm));
end
