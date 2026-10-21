function [tildeAA, mets] = diag_jacobi_greedy_grad(AA, paras)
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
diagIndxVals =  repmat(1:(nn+1):nn^2, [nn,1])' + repmat((0:(nn-1)).*(nn^2), [nn 1]); %% indexing for diagonal tubes 1 x 1 x n
[pairs_i, pairs_j] = find(triu(true(nn),1)); %find(triu(true(nn),1) + tril(true(nn),-1));


% Main loop
while(contBoo)

	tt = cputime;

	%% greedy selection
    M_buff = tildeAA(diagIndxVals);     % get diagonal along frontal slices and put in matrix
    dd = diag(M_buff);                  % diagonal entries (n x 1)

	idx = randperm(N, paras.samplesize);
	ii_indx = pairs_i(idx);
	jj_indx = pairs_j(idx);

    M_ij = M_buff(sub2ind([nn,nn], ii_indx, jj_indx)); % Extract sampled indices
    M_ji = M_buff(sub2ind([nn,nn], jj_indx, ii_indx));
    dd_ii = dd(ii_indx);
    dd_jj = dd(jj_indx);
    all_norms = abs(dd_ii .* M_ij - dd_jj .* M_ji);          % entries a_ii*a_ij - a_jj*a_ji
    [~, idx_max] = max(all_norms);           % Find maximum in k x k matrix
    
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