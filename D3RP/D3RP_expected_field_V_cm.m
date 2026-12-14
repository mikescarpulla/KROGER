function field = D3RP_expected_field_V_cm(conditions, side)
% Rough largest field (V/cm) to expect in a run, near the left or right face
% (side, default 'left'): the larger of |V|/thickness and, at a Schottky face
% (EFs_ref 'Ec') of a doped layer, the field of a depletion layer
%   sqrt(2 q N (phi_B + |V|) / eps)
% with N = |N_D - N_A| of the layer at the face, phi_B = EFs_<side>_eV and
% |V| the largest source voltage of the bias table (or bias function).
% pyKROGER: pykroger.d3rp.problem_check.expected_field_V_cm.
if nargin < 2
    side = 'left';
end
voltages = D3RP_problem_check_bias_voltages(conditions);
largestVoltage = 0;
if ~isempty(voltages)
    largestVoltage = max(abs(voltages));
end
thickness_cm = D3RP_problem_check_thickness_um(conditions)*1e-4;
field = 0;
if thickness_cm > 0
    field = largestVoltage/thickness_cm;
end
isSchottky = strcmp(D3RP_problem_check_reference(conditions, side), 'Ec');
doping = D3RP_problem_check_face_net_doping(conditions, side);
barrier = D3RP_problem_check_values(conditions, ['EFs_', side, '_eV']);
hasDepletion = isSchottky && isfinite(doping) && doping > 0 && numel(barrier) == 1 && isfield(conditions, 'eps_r');
if hasDepletion
    permittivity = conditions.eps_r*conditions.eps0;
    depletionField = sqrt(2*conditions.q*doping*(max(barrier, 0) + largestVoltage)/permittivity);
    field = max(field, depletionField);
end
end
