function [tildeAA, mets] = diag_jacobi_greedy_gain(AA, paras)
% Runs tensor diagonalization using greedy gradient sampling (random sampling option) 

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
    
	gain = zeros(paras.samplesize,1);
	for kk = 1:paras.samplesize
		ij_pair_kk = [ii_indx(kk) jj_indx(kk)];
		[~,~,gain(kk)] = find_theta(tildeAA(ij_pair_kk, ij_pair_kk, ij_pair_kk));
	end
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