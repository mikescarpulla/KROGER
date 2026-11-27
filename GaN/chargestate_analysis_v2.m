function [CTLVec,EVec,qPair,CTL,CTLMinVec,EMinVec,qMinPair,minCTL,qMinVec,E0MinVec] = chargestate_analysis_v2(qVec,E0Vec,T,numKbt,EfRange,makePlots)
% chargestate_analysis_v2 - same calculation as chargestate_analysis.m (Jacob & Tian),
% with three fixes:
%   1) Fermi range is an input (EfRange = [EfMin EfMax]); the original was fixed to [-1 2] eV.
%   2) Plot 3 labels: each transition is labelled with the CTL closest to where it occurs.
%      The original assumed CTLMinVec was ordered by decreasing Ef, which is only true when
%      qVec is entered in ASCENDING order; with descending q (template order) labels were reversed.
%   3) Optional makePlots flag (true/false) so the function can be looped over many defects.
% Extra (does not change the calculation): CTLs that fall outside EfRange are reported but
% flagged, because they are not real transitions inside the band gap.
%
% Inputs are the same as the original, plus the two optional ones:
%   qVec, E0Vec : column vectors, matching indices. E0 = formation energy at E_F = 0 (VBM),
%                 i.e. dHo - sum(dm_i*mu_i) for the chosen chemical potentials [eV]
%   T, numKbt   : kept for compatibility (not used in the calculation, as in the original)
%   EfRange     : [EfMin EfMax] in eV (default [-1 2], same as the original)
%   makePlots   : true (default) or false

    if nargin < 5 || isempty(EfRange),  EfRange  = [-1 2]; end
    if nargin < 6 || isempty(makePlots), makePlots = true;  end

    qVec  = qVec(:)';  E0Vec = E0Vec(:)';
    numq  = numel(qVec);
    if numq ~= numel(E0Vec)
        error('Charge state vector and baseline energy vector must have the same length.');
    end
    tolerance = 1e-6;

    %% All pairwise intersections (identical to the original)
    CTLVec = []; EVec = []; qPair = zeros(2,0);
    for i = 1:numq-1
        for j = i+1:numq
            x = -(E0Vec(j)-E0Vec(i))/(qVec(j)-qVec(i));
            CTLVec(end+1) = x;                          %#ok<AGROW>
            EVec(end+1)   = E0Vec(i) + qVec(i)*x;       %#ok<AGROW>
            qPair(:,end+1) = [qVec(i); qVec(j)];        %#ok<AGROW>
        end
    end

    %% Keep only intersections on the lowest-energy envelope (identical to the original)
    keep = true(size(CTLVec));
    for p = 1:numel(CTLVec)
        Eall = E0Vec + qVec*CTLVec(p);
        if any(Eall < EVec(p) - tolerance), keep(p) = false; end
    end
    CTLMinVec = CTLVec(keep); EMinVec = EVec(keep); qMinPair = qPair(:,keep);

    %% Outputs as column vectors / sorted tables (same format as the original)
    CTLVec = CTLVec(:); EVec = EVec(:); qPair = qPair';
    CTLMinVec = CTLMinVec(:); EMinVec = EMinVec(:); qMinPair = qMinPair';
    CTL    = sortrows([qPair, CTLVec, EVec], 3);
    minCTL = sortrows([qMinPair, CTLMinVec, EMinVec], 3);

    out = CTLMinVec < EfRange(1) | CTLMinVec > EfRange(2);
    if any(out)
        fprintf('  note: %d minimum CTL(s) lie outside EfRange [%.2f %.2f] eV\n', sum(out), EfRange);
    end

    qMinVec = unique(qMinPair(:))';
    E0MinVec = zeros(size(qMinVec));
    for j = 1:numel(qMinVec), E0MinVec(j) = E0Vec(find(qVec==qMinVec(j),1)); end
    if numq == 1, qMinVec = qVec; E0MinVec = E0Vec; end

    if makePlots
        Ef = linspace(EfRange(1), EfRange(2), 2000);
        %% Plot 1: all charge states and all intersections
        figure; hold on; grid on
        for i = 1:numq
            plot(Ef, E0Vec(i)+qVec(i)*Ef, 'DisplayName', sprintf('q = %d, E0 = %.2f eV', qVec(i), E0Vec(i)));
        end
        for j = 1:numel(CTLVec)
            plot(CTLVec(j), EVec(j), 'ro', 'HandleVisibility', 'off');
        end
        xlim(EfRange); xlabel('Fermi Energy (E_f) [eV]'); ylabel('Formation Energy (E) [eV]');
        title('All charge states'); legend('Location','best','Interpreter','none'); hold off

        %% Plot 2: charge states that appear on the envelope
        figure; hold on; grid on
        for k = 1:numel(qMinVec)
            plot(Ef, E0MinVec(k)+qMinVec(k)*Ef, 'DisplayName', sprintf('q = %d, E0 = %.2f eV', qMinVec(k), E0MinVec(k)));
        end
        for p = 1:numel(CTLMinVec)
            plot(CTLMinVec(p), EMinVec(p), 'ro', 'HandleVisibility', 'off');
        end
        xlim(EfRange); xlabel('Fermi Energy (E_f) [eV]'); ylabel('Formation Energy (E) [eV]');
        title('Minimum charge states'); legend('Location','best','Interpreter','none'); hold off

        %% Plot 3: piecewise lowest-energy line, transitions labelled correctly
        [low, iq] = min(E0Vec(:) + qVec(:)*Ef, [], 1);
        lowQ = qVec(iq);
        figure; hold on; grid on
        plot(Ef, low, 'b', 'LineWidth', 1.5, 'DisplayName', 'Lowest Energy Line');
        for j = 2:numel(Ef)
            if lowQ(j) ~= lowQ(j-1)
                [~, p] = min(abs(CTLMinVec - Ef(j)));          % FIX: match by position, not by order
                plot(CTLMinVec(p), EMinVec(p), 'ro', 'HandleVisibility', 'off');
                text(CTLMinVec(p), EMinVec(p), sprintf('  (%+d/%+d)  %.2f eV', lowQ(j-1), lowQ(j), CTLMinVec(p)), ...
                    'VerticalAlignment','bottom','FontSize',8);
            end
        end
        xlim(EfRange); xlabel('Fermi Energy (E_f) [eV]'); ylabel('Formation Energy (E) [eV]');
        title('Piecewise lowest formation energy'); legend('Location','northwest'); hold off
    end

    qMinVec = qMinVec(:); E0MinVec = E0MinVec(:);
end
