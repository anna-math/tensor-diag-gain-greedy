function [cc, ss, gain] = find_theta(CC)
%{
Outputs \cos(\theta) and \sin(\theta) s.t. 
\sum_{i=1}^2 \c_{iii}^2 = U^T B U is maximized,
where U = [\cos(2\theta) -\sin(2\theta)], and 
B is formed from the \tilde{C}, the 2x2x2 (p,q)

References
Lathauwer, De Moor (2001) Independent Component Analysis and 
(Simultaneous) Third-Order Tensor Diagonalization.  IEEE Trans. on
Sig. Proc. (49)10

%}


    xx = CC(1,1,1);
    yy = CC(1,1,2);
    zz = CC(1,2,2);
    tt = CC(2,2,2);

    a1 = xx*xx + tt*tt;
    a2 = yy*yy + zz*zz;
    a3 = xx*zz + yy*tt;
    a4 = zz*tt - xx*yy;

    b11 = a1;
    b12 = 1.5*a4;
    b22 = 2.25*a2 + 1.5*a3 + 0.25*a1;

    % Assume CC is real valued and explicitly compute theta
    theta = -0.25 * atan2(2*b12, b11 - b22);

    %% Compute gain
    gain = 0.5*(b22 - b11) + 0.5*hypot(b11 - b22, 2*b12);

    cc = cos(theta);
    ss = sin(theta);
end