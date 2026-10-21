function rotatedAA = jacobi_givens_pq(AA, pp, qq)
% Apply a Jacobi rotation to slices p and q along all three modes.
% Equivalent to jacobi_givens, without constructing a dense rotation matrix.

[cc, ss] = find_theta(AA([pp, qq], [pp, qq], [pp, qq]));
rotatedAA = AA;

% Mode 1: save both slices before overwriting either one.
P = rotatedAA(pp, :, :);
Q = rotatedAA(qq, :, :);
rotatedAA(pp, :, :) = cc .* P + ss .* Q;
rotatedAA(qq, :, :) = -ss .* P + cc .* Q;

% Mode 2.
P = rotatedAA(:, pp, :);
Q = rotatedAA(:, qq, :);
rotatedAA(:, pp, :) = cc .* P + ss .* Q;
rotatedAA(:, qq, :) = -ss .* P + cc .* Q;

% Mode 3.
P = rotatedAA(:, :, pp);
Q = rotatedAA(:, :, qq);
rotatedAA(:, :, pp) = cc .* P + ss .* Q;
rotatedAA(:, :, qq) = -ss .* P + cc .* Q;
end
