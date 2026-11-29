function unit_vector = crystal_direction_vector(direction, lattice_constants_A, lattice_angles_deg)
% Unit vector (1 x 3) of a crystallographic direction in the orthonormal
% crystal frame in which the defect database gives diffusion tensors:
%   e3 along c
%   e1 along a* (normal to the (100) planes, so normal to b and c)
%   e2 = e3 x e1 (along b for monoclinic, orthorhombic, tetragonal and cubic
%        lattices; in the b-c plane for a triclinic one)
% For beta-Ga2O3 (monoclinic, unique axis b) this is the (a*, b, c) frame of
% Lee, Varley, Scarpulla and Ertekin.
%   direction          '[uvw]' lattice direction u*a + v*b + w*c
%                      '(hkl)' normal to the (hkl) planes, h*a* + k*b* + l*c*
%                      (the normal of a wafer cut on (hkl))
%                      Single-digit indices can be written together, '(-201)';
%                      separate multi-digit indices by spaces or commas,
%                      '[1 0 10]'.  The sign of the vector is irrelevant for
%                      diffusion.
%   lattice_constants_A  [a b c] (Angstrom)
%   lattice_angles_deg   [alpha beta gamma] (degrees)
direction = strtrim(direction);
isDirection = numel(direction) >= 2 && direction(1) == '[' && direction(end) == ']';
isPlane = numel(direction) >= 2 && direction(1) == '(' && direction(end) == ')';
isValid = isDirection || isPlane;
if ~isValid
    error('crystal_direction_vector: ''%s'' is not ''[uvw]'' (direction) or ''(hkl)'' (plane normal)', direction)
end
indices = local_indices(direction(2:end-1), direction);

a = lattice_constants_A(1);
b = lattice_constants_A(2);
c = lattice_constants_A(3);
cos_alpha = cosd(lattice_angles_deg(1));
sin_alpha = sind(lattice_angles_deg(1));
cos_beta = cosd(lattice_angles_deg(2));
cos_gamma = cosd(lattice_angles_deg(3));
% lattice vectors (rows) in the frame: c along e3, b in the e2-e3 plane
a_y = (cos_gamma - cos_alpha*cos_beta)/sin_alpha;
a_x = sqrt(1 - cos_beta^2 - a_y^2);
lattice_vectors = [a*[a_x, a_y, cos_beta]; b*[0, sin_alpha, cos_alpha]; c*[0, 0, 1]];
if isDirection
    v = lattice_vectors'*indices(:);
else
    % reciprocal lattice vector: the columns of inv(lattice_vectors) are a*, b*, c*
    v = lattice_vectors\indices(:);
end
lengthV = norm(v);
if ~(lengthV > 0)
    error('crystal_direction_vector: ''%s'' has zero length', direction)
end
unit_vector = (v/lengthV)';
end


function indices = local_indices(body, direction)
% three integer indices from '-201', '-2 0 1' or '-2,0,1'
hasSeparator = any(body == ' ') || any(body == ',');
if hasSeparator
    tokens = regexp(body, '[-+]?\d+', 'match');
else
    tokens = regexp(body, '[-+]?\d', 'match');
end
isThree = numel(tokens) == 3;
if ~isThree
    error('crystal_direction_vector: ''%s'' needs three indices', direction)
end
indices = zeros(1, 3);
for k = 1:3
    indices(k) = str2double(tokens{k});
end
end
