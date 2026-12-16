%% E33_capture_sigma_by_charge.m
% SRH capture cross sections set by the Coulomb sign of the center
% (core/rxns_default_sigma.m; gen.capture_sigma_attractive_cm2,
% capture_sigma_neutral_cm2 and capture_sigma_repulsive_cm2 of
% rxns_generate.m; off by default).  A center attracts an electron when its
% charge is positive, is neutral at zero and repels it when negative (the
% mirror image for a hole); with the three values each SRH reaction gets the
% value of its sign, whatever the size of the charge.
%   (a) without the values the placeholders are unchanged
%   (b) the values by sign
%   (c) all three or none
%   (d) rxns_generate gives every SRH reaction of the AB wafer the value of
%       its sign and leaves every other reaction as it was
% pyKROGER: tests/test_capture_sigma_by_charge.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
charges = [-3, -2, -1, 0, 1, 2, 3];

fprintf('\n(a) the placeholders without the values\n');
[sigma_n, sigma_p] = rxns_default_sigma(charges);
expected = [1e-21, 1e-19, 1e-17, 1e-15, 1e-14, 1e-14, 1e-14];
report_check('electron capture (cm2)', max(abs(sigma_n(:)' - expected) ./ expected), 1e-14);
report_check('hole capture is the mirror image (cm2)', max(abs(sigma_p(:)' - fliplr(expected)) ./ expected), 1e-14);
other = struct('B_rad', 1e-11);
[sigma_other, ~] = rxns_default_sigma(charges, other);
report_check('other generation parameters change nothing (cm2)', max(abs(sigma_other - sigma_n)), 0);

fprintf('\n(b) the values by sign\n');
gen = struct('capture_sigma_attractive_cm2', 2e-15, 'capture_sigma_neutral_cm2', 1e-15, 'capture_sigma_repulsive_cm2', 1e-18);
[sigma_n, sigma_p] = rxns_default_sigma(charges, gen);
report_check('electron capture (cm2)', max(abs(sigma_n(:)' - [1e-18, 1e-18, 1e-18, 1e-15, 2e-15, 2e-15, 2e-15])), 0);
report_check('hole capture (cm2)', max(abs(sigma_p(:)' - [2e-15, 2e-15, 2e-15, 1e-15, 1e-18, 1e-18, 1e-18])), 0);

fprintf('\n(c) all three or none\n');
failed = false;
try
    rxns_default_sigma(charges, struct('capture_sigma_repulsive_cm2', 1e-18));
catch err
    failed = ~isempty(strfind(err.message, 'give all three'));
end
report_check('one value alone is an error', double(~failed), 0);
failed = false;
bad = gen;
bad.capture_sigma_neutral_cm2 = -1;
try
    rxns_default_sigma(charges, bad);
catch err
    failed = ~isempty(strfind(err.message, 'one number >= 0'));
end
report_check('a negative value is an error', double(~failed), 0);

fprintf('\n(d) rxns_generate on the AB wafer\n');
parameters = D3RP_hypothetical_AB_parameters();
[conditions, defects, ~] = D3RP_hypothetical_AB_setup(parameters);
base = struct('nu0_attempt', 1e13, 'r_capture_cm', 0.5e-7, 'coulomb_flag', 1, 'complex_dissociation_flag', 'DetailedBalance', 'frenkel_flag', 'On', 'B_rad', 1e-10, 'relax_Ea', 0.5, 'interband_k0', 1e13, 'polaron_nu0', 1e13, 'polaron_E_trap', [NaN, NaN], 'polaron_sigma', [NaN, NaN]);
withRule = base;
withRule.capture_sigma_attractive_cm2 = 3e-15;
withRule.capture_sigma_neutral_cm2 = 1e-15;
withRule.capture_sigma_repulsive_cm2 = 1e-18;
plain = rxns_generate(defects, conditions, base);
rule = rxns_generate(defects, conditions, withRule);
wrong = 0;
checked = 0;
for k = 1:numel(rule.category)
    isSRH = strcmp(rule.category{k}, 'SRH_e') || strcmp(rule.category{k}, 'SRH_h');
    if ~isSRH
        same = isequaln(rule.sigma(k), plain.sigma(k));
        wrong = wrong + double(~same);
        continue
    end
    carrierCharge = 1;
    if strcmp(rule.category{k}, 'SRH_e')
        carrierCharge = -1;
    end
    reactants = rule.reac{k};
    defect = reactants{~strcmp(reactants, 'e^{-}') & ~strcmp(reactants, 'h^{+}')};
    defectCharge = defects.cs_q(strcmp(defects.cs_names, defect));
    product = carrierCharge*defectCharge;
    sigmaExpected = 1e-15;
    if product > 0
        sigmaExpected = 1e-18;
    end
    if product < 0
        sigmaExpected = 3e-15;
    end
    wrong = wrong + double(rule.sigma(k) ~= sigmaExpected);
    checked = checked + 1;
end
report_check('four SRH reactions', abs(checked - 4), 0);
report_check('reactions with the wrong cross section', wrong, 0);
