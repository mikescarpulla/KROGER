function rx = kinetic_mediated_reactions(rx, med, D, S, Ns)
% Diffusion-limited reactions of mediated species (kinetic_network): kf and
% kb scale with s_r = (DA*aA + DB*aB)/(DA + DB), aX = mediator activity
% (1 if unmediated).  Depends on the diffusion coefficients D, so it is
% re-evaluated by kinetic_network_at_T.
rx.nmed = 0;
rx.medR = zeros(0, 1);
rx.medB0 = zeros(0, 1);
rx.medB = sparse(0, Ns);
rx.mt = struct('i', zeros(0, 1), 'rm', zeros(0, 1), 'r', zeros(0, 1), 'm', zeros(0, 1), 'coef', zeros(0, 1));
hasMed = med.n > 0;
if ~hasMed
    return
end
R = numel(rx.lkf);
ri = [];
ci = [];
vi = [];
for r = 1:R
    pair = rx.diffpair(r, :);
    isDiff = all(pair > 0);
    if ~isDiff
        continue
    end
    kA = find(med.sp == pair(1));
    kB = find(med.sp == pair(2));
    anyMed = ~isempty(kA) || ~isempty(kB);
    if ~anyMed
        continue
    end
    Dsum = D(pair(1)) + D(pair(2));
    b0 = 0;
    rx.medR(end+1, 1) = r;
    nr = numel(rx.medR);
    for s = 1:2
        X = pair(s);
        kX = find(med.sp == X);
        isMedX = ~isempty(kX);
        if isMedX
            [~, mm, ww] = find(med.A(kX(1), :));
            for t = 1:numel(mm)
                ri(end+1) = nr;
                ci(end+1) = mm(t);
                vi(end+1) = D(X)*ww(t)/Dsum;
            end
        else
            b0 = b0 + D(X)/Dsum;
        end
    end
    rx.medB0(nr, 1) = b0;
end
rx.nmed = numel(rx.medR);
rx.medB = sparse(ri, ci, vi, rx.nmed, Ns);
% Jacobian triplets: d(rate_r)/d(ln s_r) = rate_r; dRp_i = S_ir*rate_r*B_rm/s_r * dc_m
mi = [];
mrm = [];
mr = [];
mmv = [];
mc = [];
for k = 1:rx.nmed
    r = rx.medR(k);
    [si, ~, sv] = find(S(:, r));
    [~, mm, bb] = find(rx.medB(k, :));
    for a = 1:numel(si)
        for t = 1:numel(mm)
            mi(end+1) = si(a);
            mrm(end+1) = k;
            mr(end+1) = r;
            mmv(end+1) = mm(t);
            mc(end+1) = sv(a)*bb(t);
        end
    end
end
rx.mt.i = mi(:);
rx.mt.rm = mrm(:);
rx.mt.r = mr(:);
rx.mt.m = mmv(:);
rx.mt.coef = mc(:);
end
