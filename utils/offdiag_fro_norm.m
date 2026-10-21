function val = offdiag_fro_norm(TT)


    nn = size(TT, 1);
    diagIdx = 1:(nn^2 + nn + 1):nn^3;
    TT(diagIdx) = 0;
    val = norm(TT(:));
    
end