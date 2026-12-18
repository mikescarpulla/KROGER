function D_face = D3RP_layer_database_face_diffusion(D_node)
% The diffusion coefficients on the faces (Ns x J-1) from those at the nodes
% (Ns x J): the harmonic mean of the two nodes where they differ, their
% value where they are equal.
% Python twin: pyKROGER/src/pykroger/d3rp/layer_databases.py (face_diffusion).
left = D_node(:, 1:end-1);
right = D_node(:, 2:end);
total = left + right;
mean_value = zeros(size(left));
isPositive = total > 0;
mean_value(isPositive) = 2*left(isPositive).*right(isPositive)./total(isPositive);
D_face = mean_value;
isEqual = left == right;
D_face(isEqual) = left(isEqual);
end
