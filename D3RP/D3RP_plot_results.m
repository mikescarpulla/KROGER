function D3RP_plot_results(D3RP_sol, defects, conditions, varargin)
% Plots of a KROGER.D3RP1D anneal (D3RP_sol from KROGER.D3RP1D,
% with the defects and conditions of that run, which give the species names):
%  fig 1: band diagram (EC, EV, EFn, EFp) vs depth at selected times
%  fig 2: depth profiles of defect-family totals at the final time
%         (initial profiles dashed)
%  fig 3: all electronic carriers (band and self-trapped) vs depth at selected times
%  fig 4: depth-integrated family totals and surface growth vs time
%  fig 5: local chemical potential of each element with native defects at selected times
% Optional name/value: 'times' (s) to plot, 'min_conc' (cm^-3) threshold
% for showing a family, 'depth_scale' ('log' or 'linear').
opts.times = [];
opts.min_conc = 1e12;
opts.depth_scale = 'log';
for k = 1:2:numel(varargin)
    opts.(varargin{k}) = varargin{k+1};
end
t = D3RP_sol.t;
nt = numel(t);
noTimes = isempty(opts.times);
if noTimes
    pick = unique(round(linspace(1, nt, 6)));
else
    pick = zeros(1, numel(opts.times));
    for k = 1:numel(opts.times)
        [~, pick(k)] = min(abs(t - opts.times(k)));
    end
end
isLog = strcmp(opts.depth_scale, 'log');
sp = kinetic_species(defects, conditions, conditions.T_anneal);
fam = sp.fam_names;
nfam = numel(fam);
cols = lines(max(numel(pick), 1));

%% 1 band diagram
figure(1)
clf
hold on
for k = 1:numel(pick)
    P = D3RP_sol.prof(pick(k));
    d = local_depth(P.depth_um, isLog);
    lbl = sprintf('t = %.3g s', t(pick(k)));
    plot(d, P.EC, '-', 'Color', cols(k, :), 'DisplayName', lbl);
    plot(d, P.EV, '-', 'Color', cols(k, :), 'HandleVisibility', 'off');
    plot(d, P.EFn, '--', 'Color', cols(k, :), 'HandleVisibility', 'off');
    plot(d, P.EFp, ':', 'Color', cols(k, :), 'HandleVisibility', 'off');
end
hold off
local_xaxis(isLog)
ylabel('Energy (eV, KROGER scale)')
title('Band diagram: E_C, E_V (solid), E_{Fn} (dashed), E_{Fp} (dotted)')
legend('Location', 'best')
grid on

%% 2 defect family totals, final vs initial
figure(2)
clf
P0 = D3RP_sol.prof(1);
P1 = D3RP_sol.prof(end);
show = find(max(P1.Cfam, [], 1) > opts.min_conc | max(P0.Cfam, [], 1) > opts.min_conc);
cf = lines(max(numel(show), 1));
hold on
for k = 1:numel(show)
    f = show(k);
    plot(local_depth(P1.depth_um, isLog), P1.Cfam(:, f), '-', 'Color', cf(k, :), 'LineWidth', 1.5, 'DisplayName', fam{f});
    plot(local_depth(P0.depth_um, isLog), P0.Cfam(:, f), '--', 'Color', cf(k, :), 'HandleVisibility', 'off');
end
hold off
set(gca, 'YScale', 'log')
local_xaxis(isLog)
ylabel('Concentration (cm^{-3})')
title(sprintf('Defect totals at t = %.3g s (solid) and t = 0 (dashed)', t(end)))
legend('Location', 'eastoutside')
grid on

%% 3 electronic carriers (band carriers and self-trapped carriers)
figure(3)
clf
hold on
styles = {'-', ':', '-.', '--'};
for k = 1:numel(pick)
    P = D3RP_sol.prof(pick(k));
    d = local_depth(P.depth_um, isLog);
    for kc = 1:sp.ncar
        st = styles{mod(kc - 1, numel(styles)) + 1};
        isFirst = k == 1;
        if isFirst
            plot(d, P.C(:, sp.icar(kc)), st, 'Color', cols(k, :), 'DisplayName', sp.names{sp.icar(kc)});
        else
            plot(d, P.C(:, sp.icar(kc)), st, 'Color', cols(k, :), 'HandleVisibility', 'off');
        end
    end
end
hold off
set(gca, 'YScale', 'log')
local_xaxis(isLog)
ylabel('Concentration (cm^{-3})')
title('Electronic carriers (line style = carrier, color = time as in fig. 1)')
legend('Location', 'best')
grid on

%% 4 integrated totals and growth vs time
figure(4)
clf
subplot(2, 1, 1)
tt = t(2:end);
A = D3RP_sol.areal_fam(:, 2:end);
showA = find(max(A, [], 2) > opts.min_conc*1e-4);
hold on
for k = 1:numel(showA)
    plot(tt, A(showA(k), :), 'DisplayName', fam{showA(k)});
end
hold off
set(gca, 'XScale', 'log', 'YScale', 'log')
xlabel('Time (s)')
ylabel('Areal density (cm^{-2})')
title('Depth-integrated defect totals (simulated domain)')
legend('Location', 'eastoutside')
grid on
subplot(2, 1, 2)
plot(tt, D3RP_sol.growth_L_nm(2:end), '-', 'DisplayName', 'front surface')
hasR = ~D3RP_sol.symmetric;
if hasR
    hold on
    plot(tt, D3RP_sol.growth_R_nm(2:end), '--', 'DisplayName', 'back surface')
    hold off
end
set(gca, 'XScale', 'log')
xlabel('Time (s)')
ylabel('Surface advance (nm)')
title('Surface advance from out-diffused atoms of the growth element')
legend('Location', 'best')
grid on

%% 5 local element chemical potentials
figure(5)
clf
P1 = D3RP_sol.prof(pick(1));
els = find(any(isfinite(P1.mu), 1));
nels = numel(els);
for m = 1:nels
    iel = els(m);
    el = defects.element_names{iel};
    subplot(nels, 1, m)
    hold on
    for k = 1:numel(pick)
        P = D3RP_sol.prof(pick(k));
        plot(local_depth(P.depth_um, isLog), P.mu(:, iel), 'Color', cols(k, :), 'DisplayName', sprintf('t = %.3g s', t(pick(k))));
    end
    hold off
    local_xaxis(isLog)
    ylabel(sprintf('\\mu_{%s} (eV)', el))
    title(sprintf('Local %s chemical potential (from its native defects)', el))
    if m == 1
        legend('Location', 'best')
    end
    grid on
end
end


function d = local_depth(depth_um, isLog)
d = depth_um;
if isLog
    d = max(depth_um, 1e-4);
end
end


function local_xaxis(isLog)
if isLog
    set(gca, 'XScale', 'log')
    xlabel('Depth below the front surface (\mum)  [surface plotted at 1e-4 \mum]')
else
    xlabel('Depth below the front surface (\mum)')
end
end
