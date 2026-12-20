function [effective, derivative] = D3RP_smooth_field(field_V_cm)
% The field magnitude that the Hurkx and Poole-Frenkel factors take:
% F_eff = F^2/sqrt(F^2 + F0^2), F0 = 1 V/cm, and dF_eff/d|F|.  The same as
% |F| to F0^2/(2 F^2) (5e-11 at 1e5 V/cm) and smooth through F = 0, where
% the factors' own slopes are infinite; a hard cut at F0 made the capture
% rates jump by ~3e-4 where the field crosses zero, which stalled Newton.
% pyKROGER: pykroger.d3rp.trap_tunneling.smooth_field
fieldFloor = 1;
magnitude = abs(field_V_cm);
square = magnitude.^2 + fieldFloor^2;
effective = magnitude.^2./sqrt(square);
derivative = magnitude.*(magnitude.^2 + 2*fieldFloor^2)./square.^1.5;
end
