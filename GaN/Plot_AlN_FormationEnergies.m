%% Plot_AlN_FormationEnergies.m
% Reads the AlN KROGER defect database (template format), adds the chemical
% potential terms, and plots formation energy vs Fermi level for every defect
% so it can be compared with Liu, Chae & Kioupakis, npj Comput. Mater. (2026), Fig. 2a.
%
%   E_f(q, E_F) = dHo + q*E_F - sum_i dm_i * mu_i       (template convention)
%
% Needs: AlN_KROGER_Defect_Database.xlsx and chargestate_analysis_v2.m in the same folder.
clear; clc; close all

file  = 'AlN_KROGER_Defect_Database.xlsx';
CBM   = 6.174;            % band edge used in the Kioupakis plots [eV]
T     = 300; numKbt = 3;  % passed through (not used in the calculation)

%% Chemical potentials, order = Al, N, Si, Ge (same order as the dm columns)
% Default: the N-rich conditions of the paper's figures, read from the Inputs sheet
% (Inputs!B15:B18). Replace with your own values to explore other conditions.
mu = readmatrix(file, 'Sheet', 'Inputs', 'Range', 'B15:B18')';   % [dmu_Al dmu_N dmu_Si dmu_Ge]

%% Read the Chargestates sheet (rows 1-2 are headers/notes in the template)
C   = readcell(file, 'Sheet', 'Chargestates');
isNum = @(x) isnumeric(x) && isscalar(x) && ~isnan(x);
% a charge-state row has an integer index in column A and a defect ID in column C
% (this skips the headers and the density notes written below the table)
isRow = cellfun(@(x) isNum(x) && x == round(x) && x < 1e4, C(:,1)) & cellfun(isNum, C(:,3));
isRow(1:2) = false;
C   = C(isRow, :);
defID = cell2mat(C(:,3));
q     = cell2mat(C(:,4));
dHo   = cell2mat(C(:,5));
dm    = cell2mat(C(:,9:12));                % Al, N, Si, Ge
E0    = dHo - dm*mu';                       % formation energy at E_F = 0 (VBM)

Dsheet = readcell(file, 'Sheet', 'Defects');
names  = containers.Map('KeyType','double','ValueType','char');
for r = 3:size(Dsheet,1)
    if isnumeric(Dsheet{r,1}) && ~isempty(Dsheet{r,1}) && ~isnan(Dsheet{r,1})
        names(Dsheet{r,1}) = Dsheet{r,2};
    end
end

%% Per-defect analysis (no individual plots) and one combined figure
Ef = linspace(0, CBM, 2000);
figure('Position',[100 100 800 800]); hold on; box on
ids = unique(defID)';
cmap = lines(numel(ids));
fprintf('%-20s  charge transition levels inside the gap (eV above VBM)\n', 'Defect');
for k = 1:numel(ids)
    s = defID == ids(k);
    nm = names(ids(k));
    variant = contains(nm, ',m') || contains(nm, 'DX1');   % metastable / variant: dashed
    [~,~,~,~,CTLMin,~,qMinPair] = chargestate_analysis_v2(q(s), E0(s), T, numKbt, [0 CBM], false);
    inGap = CTLMin >= 0 & CTLMin <= CBM;
    txt = sprintf('(%+d/%+d) %.3f   ', [qMinPair(inGap,:)'; CTLMin(inGap)']);
    fprintf('%-20s  %s\n', nm, txt);
    Eline = min(E0(s) + q(s).*Ef, [], 1);
    if variant, ls = '--'; else, ls = '-'; end
    plot(Ef, Eline, ls, 'Color', cmap(k,:), 'LineWidth', 1.4, 'DisplayName', nm);
end
xlim([0 CBM]); ylim([-4 16]);
xlabel('Fermi Level (eV)'); ylabel('Formation Energy (eV)');
title('AlN defects, N-rich (rebuilt from database) — compare with Kioupakis Fig. 2a');
legend('Location','eastoutside','Interpreter','tex');
hold off

%% Single defect with the three original plots, e.g. V_Al (defect ID 1):
% s = defID == 1;
% chargestate_analysis_v2(q(s), E0(s), T, numKbt, [0 CBM], true);
