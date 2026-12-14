function factor = D3RP_caughey_thomas_factor(mobility, field_V_cm, vsat, beta)
% mu(E)/mu0 = 1 / (1 + (mu0*E/v_sat)^beta)^(1/beta), element by element
% (D3RP_velocity_saturation_inputs.m).
% pyKROGER: pykroger.d3rp.velocity_saturation.caughey_thomas_factor.
ratio = (mobility.*abs(field_V_cm)./vsat).^beta;
factor = (1 + ratio).^(-1./beta);
end
