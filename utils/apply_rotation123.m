function rotatedAA = apply_rotation123(AA, Gt)
% computes rotationAA = AA x1 Gt x2 Gt x3 Gt


nn = size(AA,1);

% Mode-1 product
rotatedAA = reshape(Gt * reshape(AA, nn, []), [nn nn nn]);

% Mode-2 product
rotatedAA = permute(rotatedAA, [2 1 3]);
rotatedAA = reshape(Gt * reshape(rotatedAA, nn, []), [nn nn nn]);
rotatedAA = ipermute(rotatedAA, [2 1 3]);

% Mode-3 product
rotatedAA = permute(rotatedAA, [3 1 2]);
rotatedAA = reshape(Gt* reshape(rotatedAA, nn, []), [nn nn nn]);
rotatedAA = ipermute(rotatedAA, [3 1 2]);

end