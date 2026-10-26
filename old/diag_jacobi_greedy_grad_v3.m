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
numPairs = numel(pairs_i);
diag_i_idx = sub2ind(dims, pairs_i, pairs_i, pairs_i);
diag_j_idx = sub2ind(dims, pairs_j, pairs_j, pairs_j);
iij_idx = sub2ind(dims, pairs_i, pairs_i, pairs_j);
jji_idx = sub2ind(dims, pairs_j, pairs_j, pairs_i);

M_ij = tildeAA(iij_idx);
M_ji = tildeAA(jji_idx);
dd_ii = tildeAA(diag_i_idx);
dd_jj = tildeAA(diag_j_idx);
all_norms = abs(dd_ii .* M_ij - dd_jj .* M_ji);          % entries a_ii*a_ij - a_jj*a_ji
norm_allnorms = norm(all_norms);
indx_pointer = 0;

% Main loop
while(contBoo)

	tt = cputime;

    %% cyclic selection
    idx = mod(indx_pointer, numPairs) + 1;
    if(all_norms(idx) > eps2 * norm_allnorms)
        pp = pairs_i(idx);
        qq = pairs_j(idx);

        %% Perform Rotation
    	tildeAA = jacobi_givens_pq(tildeAA, pp, qq);

    	%% Compute metrics 
    	mets.objErrVec(iter+1) = offdiag_fro_norm(tildeAA);
    	mets.timeVec(iter+1) = cputime - tt;
        iter = iter+1;

        %% Update lambda matrix
        M_ij = tildeAA(iij_idx);
        M_ji = tildeAA(jji_idx);
        dd_ii = tildeAA(diag_i_idx);
        dd_jj = tildeAA(diag_j_idx);
        all_norms = abs(dd_ii .* M_ij - dd_jj .* M_ji);          % entries a_ii*a_ij - a_jj*a_ji
        norm_allnorms = norm(all_norms);

    end

	%% Check exit Criteria
	if(mets.objErrVec(iter) < paras.tol || iter >= paras.maxiter)
		contBoo = false;
		break
    else
		indx_pointer = indx_pointer+1;
	end
end




end
