function [delta, ddelta] = carrier_degeneracy(x, is_band, degen, conditions)
% Degeneracy (activity) correction of electronic carriers.
%   x       = ln(c/N), K x J (one row per carrier, as in carrier_list.m)
%   is_band = K x 1 logical (true: 3D band, false: localized carrier)
%   degen   = K x 1 internal degeneracy g of localized carriers
% Returns delta = eta - x, where eta is the reduced Fermi level of the
% carrier (eta = (EF-E)/kBT for electrons, (E-EF)/kBT for holes), and
% ddelta = d(delta)/dx.  The carrier activity is exp(x + delta).
%
% Band carriers: eta = F_{1/2}^{-1}(c/N) (eta_Fermi_Dirac.m).
% Localized carriers (single occupancy, lattice gas):
%   c = N_sites*g*exp(eta)/(1 + g*exp(eta)),  N = g*N_sites
%   -> delta = -ln(1 - g*exp(x)),  ddelta = g*exp(x)/(1 - g*exp(x))
%   (the site density is the upper bound of c; beyond c = (1-1e-6)*N_sites
%   delta is continued linearly so Newton iterations stay finite)
%
% conditions.Boltz_or_FD_flag:
%   'Boltz'  : delta = 0 for all carriers
%   'FD'     : exact statistics for all carriers
%   'Hybrid' : band carriers use Boltzmann unless eta > -FD_threshold_kT,
%              exact FD above it, C1 smoothstep blend over FD_blend_kT
%              (defaults 3 and 1); localized carriers use the exact
%              lattice-gas form (it costs nothing)
delta = zeros(size(x));
ddelta = zeros(size(x));
flag = conditions.Boltz_or_FD_flag;
isBoltz = strcmpi(flag, 'Boltz');
if isBoltz
    return
end
isFD = strcmpi(flag, 'FD');
isHyb = strcmpi(flag, 'Hybrid');
isKnown = isFD || isHyb;
if ~isKnown
    error('Boltz_or_FD_flag must be Boltz, FD or Hybrid')
end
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
J = size(x, 2);
is_band = logical(is_band(:));
degen = degen(:);

%% band carriers
rb = find(is_band);
hasBand = ~isempty(rb);
if hasBand
    xb = x(rb, :);
    if isFD
        xcut = -40;
    else
        xcut = eta_lo - 0.1;
    end
    act = xb > xcut;
    db = zeros(size(xb));
    ddb = zeros(size(xb));
    anyAct = any(act(:));
    if anyAct
        xa = xb(act);
        eta = eta_Fermi_Dirac(exp(xa), 1);
        [F, Fm] = n_Fermi_Dirac(eta, 1);
        detadx = F./Fm;
        dFD = eta - xa;
        ddFD = detadx - 1;
        if isFD
            db(act) = dFD;
            ddb(act) = ddFD;
        else
            w = eta_hi - eta_lo;
            tt = (eta - eta_lo)/w;
            tt = min(max(tt, 0), 1);
            s = 3*tt.^2 - 2*tt.^3;
            dsdeta = 6*tt.*(1 - tt)/w;
            db(act) = s.*dFD;
            ddb(act) = dsdeta.*detadx.*dFD + s.*ddFD;
        end
    end
    delta(rb, :) = db;
    ddelta(rb, :) = ddb;
end

%% localized carriers (lattice gas)
rl = find(~is_band);
hasLoc = ~isempty(rl);
if hasLoc
    g = repmat(degen(rl), 1, J);
    y = g.*exp(x(rl, :));
    y0 = 1 - 1e-6;
    dl = -log(1 - min(y, y0));
    ddl = y./(1 - y);
    over = y > y0;
    anyOver = any(over(:));
    if anyOver
        x0 = log(y0./g(over));
        d0 = -log(1 - y0);
        dd0 = y0/(1 - y0);
        xo = x(rl, :);
        dl(over) = d0 + dd0*(xo(over) - x0);
        ddl(over) = dd0;
    end
    delta(rl, :) = dl;
    ddelta(rl, :) = ddl;
end
end
