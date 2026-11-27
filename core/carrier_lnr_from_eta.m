function x = carrier_lnr_from_eta(eta, is_band, degen, conditions)
% Inverse of carrier_degeneracy.m: given the reduced Fermi level eta of
% each carrier (K x J; eta = (EF-E)/kBT for electrons, (E-EF)/kBT for
% holes) returns x = ln(c/N), consistent with carrier_degeneracy, i.e. the
% solution of x + delta(x) = eta.
%   band carriers      : x = ln F_{1/2}(eta)  (Boltzmann x = eta, or the
%                        Hybrid blend, according to Boltz_or_FD_flag)
%   localized carriers : x = eta - ln(1 + g*exp(eta))   (lattice gas)
x = eta;
flag = conditions.Boltz_or_FD_flag;
isBoltz = strcmpi(flag, 'Boltz');
if isBoltz
    return
end
isFD = strcmpi(flag, 'FD');
J = size(eta, 2);
is_band = logical(is_band(:));
degen = degen(:);

%% band carriers
rb = find(is_band);
hasBand = ~isempty(rb);
if hasBand
    eb = eta(rb, :);
    if isFD
        xb = log(n_Fermi_Dirac(eb, 1));
    else
        thr = 3;
        blend = 1;
        hasThr = isfield(conditions, 'FD_threshold_kT');
        if hasThr
            thr = conditions.FD_threshold_kT;
        end
        hasBlend = isfield(conditions, 'FD_blend_kT');
        if hasBlend
            blend = conditions.FD_blend_kT;
        end
        eta_hi = -thr;
        eta_lo = eta_hi - blend;
        xb = eb;
        hi = eb >= eta_hi;
        anyHi = any(hi(:));
        if anyHi
            xb(hi) = log(n_Fermi_Dirac(eb(hi), 1));
        end
        mid = (eb > eta_lo - 0.1) & (eb < eta_hi);
        anyMid = any(mid(:));
        if anyMid
            em = eb(mid);
            xm = em - 0.01;
            isBandOne = true;
            for it = 1:40
                [d, dd] = carrier_degeneracy(xm(:)', isBandOne, 1, conditions);
                res = xm(:)' + d - em(:)';
                xm = xm(:)' - res./(1 + dd);
                resmax = max(abs(res));
                isDone = resmax < 1e-14;
                if isDone
                    break
                end
            end
            xb(mid) = xm;
        end
    end
    x(rb, :) = xb;
end

%% localized carriers
rl = find(~is_band);
hasLoc = ~isempty(rl);
if hasLoc
    el = eta(rl, :);
    zl = el + log(repmat(degen(rl), 1, J));
    softplus = max(zl, 0) + log1p(exp(-abs(zl)));
    x(rl, :) = el - softplus;
end
end
