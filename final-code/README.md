# Tensor diagonalization with gain-greedy Jacobi rotations

MATLAB implementations and numerical experiments for approximately diagonalizing real, symmetric third-order tensors. The code compares cyclic, random, gradient-greedy, and gain-greedy selection of Jacobi rotation pairs, with an emphasis on how candidate sample size affects convergence and computational cost.

## Method

Given an `n × n × n` tensor, each iteration selects an index pair `(p, q)`, computes a rotation from the corresponding `2 × 2 × 2` subtensor, and applies the same orthogonal transformation along all three modes. The local rotation maximizes the sum of squared diagonal entries for that pair.

The methods differ in how they choose the pair:

| Function | Pair selection |
| --- | --- |
| `diag_jacobi_cyclic` | Cycles through all pairs with `p < q`. |
| `diag_jacobi_random` | Chooses two distinct indices at random. |
| `diag_jacobi_greedy_grad` | Samples candidate pairs and selects the largest gradient-based score. |
| `diag_jacobi_greedy_gain` | Samples candidate pairs and selects the largest predicted increase in diagonal energy. |

Both greedy methods sample without replacement at each iteration. Setting `samplesize = n*(n-1)/2` evaluates every pair; setting it to `1` selects a single random candidate.

## Requirements and setup

- MATLAB. The experiment scripts use `exportgraphics` (introduced in R2020a).
- Statistics and Machine Learning Toolbox for `randsample`, used by the random baseline.
- No external tensor toolbox is required.

From MATLAB, change to this `final-code` directory and add the implementation and utilities to the path:

```matlab
addpath(pwd);
addpath(fullfile(pwd, 'utils'));
```

## Quick start

This example constructs a symmetric tensor by rotating a diagonal tensor, runs the gain-greedy method, and plots its off-diagonal error:

```matlab
rng(0);
n = 10;
D = zeros(n, n, n);
diagIdx = sub2ind([n n n], 1:n, 1:n, 1:n);
D(diagIdx) = 1:n;
[Q, ~] = qr(randn(n));
A = apply_rotation123(D, Q);
A = A / norm(A(:));

paras = struct('maxiter', 100, 'tol', 1e-8, 'samplesize', n);
[T, mets] = diag_jacobi_greedy_gain(A, paras);

semilogy(0:numel(mets.objErrVec)-1, mets.objErrVec);
xlabel('Rotations');
ylabel('Off-diagonal Frobenius norm');
grid on;
```

Replace the solver with `diag_jacobi_greedy_grad` or `diag_jacobi_random` to try another selection rule. See the current-code notes below before using the cyclic method or experiment scripts.

## Solver interface

```matlab
[T, mets] = diag_jacobi_greedy_gain(A, paras);
```

`A` should be a real, symmetric `n × n × n` numeric array with `n >= 2`. Inputs are assumed to satisfy these conditions; the routines do not validate them.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `paras.maxiter` | `100` | Iteration limit; see the stopping-condition note below. |
| `paras.tol` | `0` | Stop when the off-diagonal Frobenius norm is strictly below this value. |
| `paras.samplesize` | `n*(n-1)/2` | Candidate count for the greedy methods; use an integer from `1` through `n*(n-1)/2`. Ignored by cyclic and random selection. |

Pass `struct()` to use defaults. Missing or empty parameter fields receive their default values.

Outputs:

- `T`: the transformed tensor. The routines do not return the accumulated orthogonal transformation.
- `mets.objErrVec`: off-diagonal Frobenius norm, including the initial value. Only entries `T(i,i,i)` count as diagonal; all other entries contribute to the error.
- `mets.timeVec`: CPU seconds for each iteration, preceded by an initial zero. Use `cumsum(mets.timeVec)` for cumulative recorded CPU time. Timing boundaries differ slightly between solvers: gain-greedy excludes the error calculation, while the other methods include it.

The reported error is an absolute norm, not squared energy or a relative error. Normalize the input if comparable scales are needed.

## Experiments

Run these scripts from the `final-code` directory after setting up the MATLAB path:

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

The current scripts use `nn = 200`, `sig = 0`, `paras.maxiter = 1000`, and `numTrials = 20`. Edit the parameter block at the top of each script to change the configuration. Full candidate evaluation at this dimension can be expensive; smaller dimensions and fewer trials are useful for initial runs.

Each script plots mean error against cumulative mean CPU time, and mean error against iteration with a shaded minimum-to-maximum range across trials. With `savebool = true`, figures are saved beside the scripts in `figs/` as MATLAB `.fig` files and 600-DPI PNGs. Filenames include the script name, dimension, and noise level; rerunning the same configuration overwrites its figure files.

The baseline script generates a new tensor for every trial. The other two scripts generate one tensor and reuse it across trials and sample sizes. The scripts do not set a random seed. For repeatable random draws, call `rng(0)` before running a script; recorded CPU times will still vary.

Existing results in `figs/` include baseline figures for dimensions 50 and 200, plus sample-size and greedy-method comparisons at dimension 50. These files may reflect settings different from the current script defaults.

## Current-code notes

These implementation details matter when reproducing the experiments:

- `diag_jacobi_cyclic.m` initializes its error using `offdiag(tildeAA)`, but no `offdiag` implementation is included. Change that call to `offdiag_fro_norm(tildeAA)` before running the cyclic baseline.
- All three experiment scripts normalize a three-dimensional array with `norm(AA, 'fro')`. For MATLAB numeric arrays, replace this with `norm(AA(:))` to compute the tensor Frobenius norm.
- Solvers check `iter > paras.maxiter` after applying a rotation. Unless tolerance stops them earlier, they perform `maxiter + 1` rotations. With the default tolerance of zero, the strict tolerance comparison cannot trigger for a nonnegative norm.
- The solvers assume symmetry, but the scripts' optional `sig .* randn(nn,nn,nn)` noise is not symmetrized. The default `sig = 0` preserves symmetry; use symmetric noise when testing nonzero noise under the stated assumptions.
- Experiment scripts clear the workspace, close figures, and clear the command window when started.

## Files

```text
final-code/
├── diag_jacobi_cyclic.m
├── diag_jacobi_random.m
├── diag_jacobi_greedy_grad.m
├── diag_jacobi_greedy_gain.m
├── jacobi_givens.m                 # Compute and apply one Jacobi rotation
├── exp_compare_baseline.m
├── exp_compare_ggrad_v_ggain.m
├── exp_vary_samplesize_ggain.m
├── utils/
│   ├── apply_rotation123.m         # Apply a matrix along all three modes
│   ├── find_theta.m                # Compute rotation angle and predicted gain
│   ├── offdiag_fro_norm.m          # Measure off-diagonal error
│   └── plotMinMaxShade.m           # Plot a curve with a shaded range
└── figs/                          # Saved experiment figures
```

## Reference

The rotation helper `utils/find_theta.m` cites De Lathauwer and De Moor (2001), *Independent Component Analysis and (Simultaneous) Third-Order Tensor Diagonalization*, IEEE Transactions on Signal Processing, 49(10).
