# Tensor diagonalization with gain-greedy Jacobi rotations

MATLAB implementations and numerical experiments for approximately diagonalizing real, symmetric third-order tensors. The code compares cyclic, random, gradient-greedy, and gain-greedy selection of Jacobi rotation pairs, with an emphasis on how candidate sample size affects convergence and computational cost.

## Method

Given an `n × n × n` tensor, each iteration selects an index pair `(p, q)`, computes a rotation from the corresponding `2 × 2 × 2` subtensor, and applies the same orthogonal transformation along all three modes. The local rotation maximizes the sum of squared diagonal entries for that pair. All four solvers use `jacobi_givens_pq`, which updates only slices `p` and `q` along each mode instead of constructing and multiplying by a dense rotation matrix. The original dense implementation, `jacobi_givens`, is retained for reference.

The methods differ in how they choose the pair:

| Function | Pair selection |
| --- | --- |
| `diag_jacobi_cyclic` | Cycles through all pairs with `p < q`. |
| `diag_jacobi_random` | Chooses two distinct indices at random. |
| `diag_jacobi_greedy_grad_v2` | Samples candidate pairs and selects the largest gradient-based score. |
| `diag_jacobi_greedy_gain_v2` | Samples candidate pairs and selects the largest predicted increase in diagonal energy. |

The v2 gain-greedy solver evaluates candidate gains with vectorized operations. The v2 gradient-greedy solver precomputes tensor indices and reads only the sampled entries. Earlier greedy implementations are retained in `old/`.

Both greedy methods sample without replacement at each iteration. Setting `samplesize = n*(n-1)/2` evaluates every pair; setting it to `1` selects a single random candidate.

## Requirements and setup

- MATLAB. The experiment scripts use `exportgraphics` (introduced in R2020a).
- Statistics and Machine Learning Toolbox for `randsample`, used by the random baseline.
- No external tensor toolbox is required.

From MATLAB, change to the repository root and add the utilities to the path:

```matlab
addpath('utils');
```

## Quick start

This example constructs a symmetric tensor by rotating a diagonal tensor, runs the gain-greedy method, and plots its off-diagonal error:

```matlab
addpath('utils');
rng(0);
n = 10;
D = zeros(n, n, n);
diagIdx = sub2ind([n n n], 1:n, 1:n, 1:n);
D(diagIdx) = 1:n;
[Q, ~] = qr(randn(n));
A = apply_rotation123(D, Q);
A = A / norm(A(:));

paras = struct('maxiter', 100, 'tol', 1e-8, 'samplesize', n);
[T, mets] = diag_jacobi_greedy_gain_v2(A, paras);

semilogy(0:numel(mets.objErrVec)-1, mets.objErrVec);
xlabel('Rotations');
ylabel('Off-diagonal Frobenius norm');
grid on;
```

Replace the solver with `diag_jacobi_greedy_grad_v2` or `diag_jacobi_random` to try another selection rule.

## Solver interface

```matlab
[T, mets] = diag_jacobi_greedy_gain_v2(A, paras);
```

`A` should be a real, symmetric `n × n × n` numeric array with `n >= 2`. Inputs are assumed to satisfy these conditions; the routines do not validate them.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `paras.maxiter` | `100` | Iteration limit. |
| `paras.tol` | `0` | Stop when the off-diagonal Frobenius norm is strictly below this value. |
| `paras.samplesize` | `n*(n-1)/2` | Candidate count for the greedy methods; use an integer from `1` through `n*(n-1)/2`. Ignored by cyclic and random selection. |

Pass `struct()` to use defaults. Missing or empty parameter fields receive their default values.

Outputs:

- `T`: the transformed tensor. The routines do not return the accumulated orthogonal transformation.
- `mets.objErrVec`: off-diagonal Frobenius norm, including the initial value. Only entries `T(i,i,i)` count as diagonal; all other entries contribute to the error.
- `mets.timeVec`: CPU seconds for each iteration, preceded by an initial zero. Use `cumsum(mets.timeVec)` for cumulative recorded CPU time. Each solver includes pair selection, rotation, and error calculation in its iteration timing.

The reported error is an absolute norm, not squared energy or a relative error. Normalize the input if comparable scales are needed.

## Experiments

Run these scripts from the repository root. Each script adds `utils` to the MATLAB path:

```matlab
exp_compare_baseline
exp_compare_ggrad_v_ggain
exp_vary_samplesize_ggain
```

| Script | Comparison |
| --- | --- |
| `exp_compare_baseline.m` | All four methods, using all candidate pairs for both greedy methods. |
| `exp_compare_ggrad_v_ggain.m` | Gradient-greedy versus gain-greedy with sample sizes `n` and `n*(n-1)/2`. |
| `exp_vary_samplesize_ggain.m` | Gain-greedy with sample sizes `1`, `floor(sqrt(n))`, `n`, and `n*(n-1)/2`. |

The baseline and varying-sample-size scripts currently use `nn = 200`; the gain-versus-gradient comparison uses `nn = 50`. All three use `sig = 0`, `paras.maxiter = 1000`, and `numTrials = 20`. All experiments use the v2 greedy implementations. Edit the parameter block at the top of each script to change the configuration. Full candidate evaluation at larger dimensions can be expensive; smaller dimensions and fewer trials are useful for initial runs.

Each script plots mean error against cumulative mean CPU time, and mean error against iteration with a shaded minimum-to-maximum range across trials. With `savebool = true`, figures are saved beside the scripts in `figs/` as MATLAB `.fig` files and 600-DPI PNGs. Filenames include the script name, dimension, and noise level; rerunning the same configuration overwrites its figure files.

The baseline script generates a new tensor for every trial. The other two scripts generate one tensor and reuse it across trials and sample sizes. Each script sets `rng(0, 'twister')` before generating tensors and sampling pairs. Edit that seed to run a different reproducible experiment; recorded CPU times will still vary. The sample-size and greedy-method comparison scripts average optional Gaussian noise across all six mode permutations to preserve symmetry.

Plots use blue for cyclic selection, vermillion for random selection, black for gradient-greedy, and teal for gain-greedy. Full-sample greedy curves are solid. In the gain-versus-gradient comparison, `s = n` curves are dashed. In the varying-sample-size experiment, gain-greedy curves use dotted, dash-dot, dashed, and solid styles for `s = 1`, `floor(sqrt(n))`, `n`, and `n*(n-1)/2`, respectively. Shaded bands use the matching curve colors. Legends use MATLAB's LaTeX interpreter, with the full sample count displayed as $\frac{n^2-n}{2}$.

Existing results in `figs/` include baseline figures for dimensions 50 and 200, plus sample-size and greedy-method comparisons at dimensions 50 and 200. These files may reflect settings different from the current script defaults.

## Reopen and export figures

Reopen a saved figure for editing without rerunning the experiment:

```matlab
fig = openfig(fullfile('figs', 'exp_compare_baseline_nn200_sig0.fig'), ...
    'new', 'visible');
set(findall(fig, 'Type', 'legend'), 'Interpreter', 'latex');
```

Export the current figure as a 600-DPI PNG:

```matlab
exportgraphics(gcf, 'filename.png', 'Resolution', 600);
```

To retain edits in a MATLAB figure file, save it with its visibility enabled:

```matlab
set(gcf, 'Visible', 'on');
savefig(gcf, 'filename.fig');
```

## Files

```text
tensor-diag-gain-greedy/
├── README.md
├── diag_jacobi_cyclic.m
├── diag_jacobi_random.m
├── diag_jacobi_greedy_grad_v2.m     # Precomputed indices and sampled-entry extraction
├── diag_jacobi_greedy_gain_v2.m     # Vectorized candidate gain evaluation
├── jacobi_givens_pq.m              # Slice-based Jacobi rotation used by all solvers
├── jacobi_givens.m                 # Original dense rotation for reference
├── exp_compare_baseline.m
├── exp_compare_ggrad_v_ggain.m
├── exp_vary_samplesize_ggain.m
├── old/                           # Earlier greedy implementations
├── utils/
│   ├── apply_rotation123.m         # Apply a matrix along all three modes
│   ├── find_theta.m                # Compute rotation angle and predicted gain
│   ├── offdiag_fro_norm.m          # Measure off-diagonal error
│   └── plotMinMaxShade.m           # Plot a curve with a shaded range
└── figs/                          # Saved experiment figures
```

## Reference

The rotation helper `utils/find_theta.m` cites De Lathauwer and De Moor (2001), *Independent Component Analysis and (Simultaneous) Third-Order Tensor Diagonalization*, IEEE Transactions on Signal Processing, 49(10).
