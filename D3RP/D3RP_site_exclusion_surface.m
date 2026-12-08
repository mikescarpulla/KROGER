function c = D3RP_site_exclusion_surface(siteExclusion, lncDilute, active)
% Concentrations (Ns x 1) at a surface with fixed chemical potentials and
% site exclusion: c_i = exp(lncDilute_i)*prod_s (1 - theta_s)^n_is, with theta
% from the species held at the surface (logical mask active; the others are
% ignored).  Newton iteration in ln(1 - theta).
count = siteExclusion.count;
occupancy = siteExclusion.occupancy;
S = size(count, 1);
lnc = lncDilute(:);
lnc(~active) = -Inf;
logFree = zeros(S, 1);
for iteration = 1:200
    c = exp(min(lnc + count'*logFree, 690));
    freeSites = exp(logFree);
    residual = freeSites - 1 + occupancy*c;
    converged = max(abs(residual./max(freeSites, 1e-30))) < 1e-13;
    if converged
        break
    end
    jacobian = diag(freeSites) + (occupancy.*c')*count';
    step = -(jacobian\residual);
    logFree = min(logFree + max(min(step, 5), -5), 0);
end
c = exp(min(lnc + count'*logFree, 690));
c(~active) = 0;
end
