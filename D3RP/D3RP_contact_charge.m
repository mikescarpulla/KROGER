function charge = D3RP_contact_charge(result, epsilon)
% Charge on the left contact (C/cm^2) at the last output of a KROGER.D3RP1D
% or D3RP1D_TD result: eps*E at the first face (epsilon in F/cm).
P = result.prof(end);
x = P.x_um*1e-4;
charge = -epsilon*(P.psi(2) - P.psi(1))/(x(2) - x(1));
end
