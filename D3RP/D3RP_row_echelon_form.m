function [R, pivots] = D3RP_row_echelon_form(A)
% Reduced row echelon form of A, partial pivoting on each column in turn;
% entries below 1e-10 times the largest entry are zero.  Returns R and the
% pivot columns.  Used for the conservation laws of the steady state
% (D3RP_conservation_laws.m, D3RP_steady_state.m).
% pyKROGER: pykroger.d3rp.steady_state.rref
R = double(A);
[rows, cols] = size(R);
scale = 0;
if ~isempty(R)
    scale = max(abs(R(:)));
end
threshold = 1e-10*max(scale, 1);
pivots = zeros(1, 0);
r = 1;
for c = 1:cols
    if r > rows
        break
    end
    [value, k] = max(abs(R(r:end, c)));
    k = k + r - 1;
    if value <= threshold
        R(r:end, c) = 0;
        continue
    end
    R([r k], :) = R([k r], :);
    R(r, :) = R(r, :)/R(r, c);
    for i = 1:rows
        if i ~= r
            R(i, :) = R(i, :) - R(i, c)*R(r, :);
        end
    end
    R(abs(R) <= threshold) = 0;
    pivots(end+1) = c;
    r = r + 1;
end
end
