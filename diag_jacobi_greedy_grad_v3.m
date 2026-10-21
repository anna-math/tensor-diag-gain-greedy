function [tildeAA, mets] = diag_jacobi_greedy_grad_v3(AA, paras)
% Runs gradient-greedy diagonalization using precomputed sampled-entry indices 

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

eps2 = 2/(5*nn);

%% MAIN 
% Pre-computation for selection scheme 
[pairs_i, pairs_j] = find(triu(true(nn),1));
dims = [nn nn nn];
diag_i_idx = sub2ind(dims, pairs_i, pairs_i, pairs_i);
diag_j_idx = sub2ind(dims, pairs_j, pairs_j, pairs_j);
iij_idx = sub2ind(dims, pairs_i, pairs_i, pairs_j);
jji_idx = sub2ind(dims, pairs_j, pairs_j, pairs_i);


% Main loop
while(contBoo)

	tt = cputime;

	%% greedy selection

	idx = randperm(N, paras.samplesize);
	ii_indx = pairs_i(idx);
	jj_indx = pairs_j(idx);

    M_ij = tildeAA(iij_idx(idx));
    M_ji = tildeAA(jji_idx(idx));
    dd_ii = tildeAA(diag_i_idx(idx));
    dd_jj = tildeAA(diag_j_idx(idx));
    all_norms = abs(dd_ii .* M_ij - dd_jj .* M_ji);          % entries a_ii*a_ij - a_jj*a_ji
    all_norms(all_norms < eps2*norm(all_norms)) = 0;
    buff = all_norms > eps2*norm(all_norms);
    idx_pick = randsample(1:N, 1, 'true', buff / sum(buff));
    pp = ii_indx(idx_pick);         % Convert back to original n x n indices
    qq = jj_indx(idx_pick);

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