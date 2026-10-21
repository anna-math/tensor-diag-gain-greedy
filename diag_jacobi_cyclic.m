function [tildeAA, mets] = diag_jacobi_cyclic(AA, paras)
% Runs tensor diagonalization using cyclic selection 
%
%% INPUTS 
% AA - n x n x n symmetric tensor 
% paras - structure containing parameters 
%	.maxiter: maximum number of iterations
%	.tol: off-diagonal energy tolerance 
%
%% OUTPUTS
% tildeAA - n x n x n approximately diagonalized tensor 
% mets - structure containing metrics
%	.objErrVec - objective function error over all iterations 
%	.timeVec - cpu runtime per iteration 
%


%% Set up 

nn = size(AA,1);

if ~isfield(paras, 'maxiter') || isempty(paras.maxiter)
    paras.maxiter = 100;
end

if ~isfield(paras, 'tol') || isempty(paras.tol)
    paras.tol = 0;
end


%% Initialization
tildeAA = AA; 
mets.objErrVec = [];
mets.objErrVec(1) = offdiag_fro_norm(tildeAA);
mets.timeVec = [];
mets.timeVec(1) = 0;
contBoo = true;
iter = 1;


%% MAIN 
% Pre-computation for selection scheme 
[rows, cols] = find(triu(true(nn), 1));
numPairs = numel(rows);
indx_pointer = 0;

% Main loop
while(contBoo)

	tt = cputime;

	%% cyclic selection
	idx = mod(indx_pointer, numPairs) + 1;
    pp = rows(idx);
    qq = cols(idx);

	%% Perform Rotation
	tildeAA = jacobi_givens_pq(tildeAA, pp, qq);

	%% Compute metrics 
	mets.objErrVec(iter+1) = offdiag_fro_norm(tildeAA);
	mets.timeVec(iter+1) = cputime - tt;

	%% Check exit Criteria
	if(mets.objErrVec(iter+1) < paras.tol || iter >= paras.maxiter)
		contBoo = false;
		break
	else
		iter = iter+1;
		indx_pointer = indx_pointer+1;
	end
end




end