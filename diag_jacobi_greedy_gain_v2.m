function [tildeAA, mets] = diag_jacobi_greedy_gain_v2(AA, paras)
% Runs tensor diagonalization using vectorized gain-greedy sampling 

%
%% INPUTS 
% AA - n x n x n symmetric tensor 
% paras - structure containing parameters 
%	.maxiter: maximum number of iterations
%	.tol: off-diagonal energy tolerance 
%	.samplesize: number of entries to subsample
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

N = nn*(nn-1)/2;
if ~isfield(paras, 'samplesize') || isempty(paras.samplesize)
    paras.samplesize = N;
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
[pairs_i, pairs_j] =find(triu(true(nn),1)); %find(triu(true(nn),1) + tril(true(nn),-1));

% Main loop
while(contBoo)

	tt = cputime;

	%% greedy selection
	idx = randperm(N, paras.samplesize);
	ii_indx = pairs_i(idx);
	jj_indx = pairs_j(idx);
    
	% Evaluate candidate gains together, without computing unused angles.
	dims = [nn nn nn];
	ii = ii_indx(:);
	jj = jj_indx(:);
	xx = tildeAA(sub2ind(dims, ii, ii, ii));
	yy = tildeAA(sub2ind(dims, ii, ii, jj));
	zz = tildeAA(sub2ind(dims, ii, jj, jj));
	tt_diag = tildeAA(sub2ind(dims, jj, jj, jj));

	b11 = xx.^2 + tt_diag.^2;
	b12 = 1.5 .* (zz .* tt_diag - xx .* yy);
	b22 = 2.25 .* (yy.^2 + zz.^2) ...
	    + 1.5 .* (xx .* zz + yy .* tt_diag) ...
	    + 0.25 .* b11;
	gain = 0.5 .* (b22 - b11) ...
	    + 0.5 .* hypot(b11 - b22, 2 .* b12);
	[~, idx_max] = max(abs(gain));           % Find maximum 
    pp = ii_indx(idx_max);         % Convert back to original n x n indices
    qq = jj_indx(idx_max);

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
	end
end




end