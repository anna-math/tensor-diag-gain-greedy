function [rotatedAA] = jacobi_givens(AA, pp, qq)
%% Given index p,q applied givens rotations to each mode 


	nn = size(AA,1);
	
	%% Compute Theta
    
	[cc,ss] = find_theta(AA([pp,qq], [pp, qq], [pp, qq]));

	%% Construct Givens Rotation Gt 
	Gt = eye(nn);
    Gt(pp,pp) = cc;
    Gt(qq,qq) = cc;
    Gt(pp,qq) = -ss;
    Gt(qq,pp) = ss;

	%% Apply Gt to each mode of AA
	rotatedAA = apply_rotation123(AA, Gt');


end