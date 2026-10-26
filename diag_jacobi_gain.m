function [tildeAA, mets] = diag_jacobi_gain(AA, paras)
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
[ii, jj] = find(triu(true(nn), 1));

% MATLAB column-major linear indices
diag_idx = (1:nn).' * (nn^2 + nn + 1) - nn^2 - nn;

idx_xx = diag_idx(ii);
idx_yy = ii + nn .* (ii - 1) + nn^2 .* (jj - 1);
idx_zz = ii + nn .* (jj - 1) + nn^2 .* (jj - 1);
idx_tt = diag_idx(jj);

% Main loop
while(contBoo)

	tt = cputime;

	%% greedy selection
	%idx = randperm(N, paras.samplesize);
	%ii_indx = pairs_i(idx);
	%jj_indx = pairs_j(idx);
    
	% Evaluate candidate gains together, without computing unused angles.
    xx      = tildeAA(idx_xx);
    yy      = tildeAA(idx_yy);
    zz      = tildeAA(idx_zz);
    tt_diag = tildeAA(idx_tt);

	b11 = xx.^2 + tt_diag.^2;
	b12 = 1.5 .* (zz .* tt_diag - xx .* yy);
	b22 = 2.25 .* (yy.^2 + zz.^2) ...
	    + 1.5 .* (xx .* zz + yy .* tt_diag) ...
	    + 0.25 .* b11;
	gain = 0.5 .* (b22 - b11) ...
	    + 0.5 .* hypot(b11 - b22, 2 .* b12);
	[~, idx_max] = max(abs(gain));           % Find maximum 
    pp = ii(idx_max);         % Convert back to original n x n indices
    qq = jj(idx_max);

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