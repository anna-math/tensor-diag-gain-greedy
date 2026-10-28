# Tensor diagonalization with gain-greedy Jacobi rotations

MATLAB implementations of Jacobi methods for approximately diagonalizing real, symmetric third-order tensors. The active experiment compares cyclic selection, threshold-based Jacobi-G, Jacobi-G-max, and gain-greedy selection.

## Methods

Each iteration selects a pair `(p, q)`, computes a rotation from its `2 × 2 × 2` subtensor, and applies the same orthogonal transformation along all three modes. All active solvers use `jacobi_givens_pq`, which updates only the affected slices instead of multiplying by a dense rotation matrix.

For the current tensor `A`, define the gradient score

$$
g_{ij}=\left|A_{iii}A_{iij}-A_{jjj}A_{jji}\right|,\qquad i<j.
$$

For symmetric tensors, `A(j,j,i) = A(i,j,j)`.

| Function | Pair selection |
| --- | --- |
| `diag_jacobi_cyclic` | Visits pairs cyclically in MATLAB's upper-triangular, column-major order. |
| `diag_jacobi_g` | Scans pairs cyclically and accepts a pair when its gradient score exceeds `2/(5*n)` times the Euclidean norm of all pair scores. This threshold coefficient is currently hardcoded. |
| `diag_jacobi_g_max` | Selects the largest gradient score among sampled pairs; the default evaluates all pairs. |
| `diag_jacobi_gain` | Selects the largest predicted increase in diagonal energy over all pairs, using vectorized evaluation and precomputed linear indices. |

The angle optimizes the selected pair's diagonal energy. The gradient score measures a local directional derivative; gain-greedy evaluates the predicted improvement after optimizing the angle.

## Requirements and setup

Use MATLAB R2023b or later for the baseline experiment, which uses [`yscale`](https://www.mathworks.com/help/matlab/ref/yscale.html) for logarithmic axes. PNG export uses `exportgraphics`. The active code uses built-in MATLAB operations and requires no external tensor toolbox.

Change MATLAB's current directory to the repository root, then add the utilities:

```matlab
addpath('utils');
```

The experiment adds this path automatically. Archived code in `old/` is not required; keep that folder off the MATLAB path when running the active implementation.

## Quick start

Construct a symmetric tensor by rotating a diagonal tensor and run gain-greedy:

```matlab
addpath('utils');
rng(0, 'twister');
n = 10;
D = zeros(n, n, n);
diagIdx = sub2ind([n n n], 1:n, 1:n, 1:n);
D(diagIdx) = 1:n;
[Q, ~] = qr(randn(n));
A = apply_rotation123(D, Q);
A = A / norm(A(:));

paras = struct('maxiter', 100, 'tol', 1e-8);
[T, mets] = diag_jacobi_gain(A, paras);

semilogy(0:numel(mets.objErrVec)-1, mets.objErrVec);
xlabel('Rotations');
ylabel('Off-diagonal Frobenius norm');
grid on;
```

Replace `diag_jacobi_gain` with another function from the methods table to compare selection rules.

## Solver interface

```matlab
[T, mets] = diag_jacobi_gain(A, paras);
```

The common interface accepts a real, symmetric `n × n × n` tensor with `n >= 2` and a parameter structure. Pass `struct()` to use defaults; missing or empty fields receive their defaults.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `paras.maxiter` | `100` | Requested iteration limit. |
| `paras.tol` | `0` | Off-diagonal Frobenius norm stopping threshold, using a strict comparison. |
| `paras.samplesize` | `n*(n-1)/2` | Candidate count for `diag_jacobi_g_max`; use an integer from `1` through `n*(n-1)/2`. The other active solvers do not use this setting. |

`diag_jacobi_g_max` draws candidates without replacement each iteration. Full sampling selects the largest gradient score over all pairs; smaller samples give a subsampled variant. `diag_jacobi_gain` always evaluates all pairs.

Outputs:

- `T`: the transformed tensor; the accumulated orthogonal matrix is not returned.
- `mets.objErrVec`: off-diagonal Frobenius norm, including the initial value. Only entries `T(i,i,i)` count as diagonal.
- `mets.timeVec`: recorded CPU seconds per accepted rotation, preceded by zero. Use `cumsum(mets.timeVec)` for cumulative recorded time. Initialization is excluded; Jacobi-G records accepted-pair iterations, including score refreshes, but excludes skipped-pair checks.

The error is an absolute norm rather than squared energy. Normalizing the input makes error scales comparable.

## Baseline experiment

From the repository root, run:

```matlab
exp_compare_baseline
```

The current configuration uses `nn = 50`, `sig = 1`, `paras.maxiter = 5000`, and `numTrials = 20`. Edit the parameter block at the top of the script to change these values. Gain-greedy evaluates all pairs, and Jacobi-G-max uses all pairs by default.

Each trial generates a diagonal tensor with random integer diagonal entries, rotates it with an orthogonal matrix obtained from an SVD of a Gaussian matrix, generates an i.i.d. standard Gaussian noise tensor, averages it across all six index permutations to enforce symmetry, adds `sig` times that symmetrized noise, and normalizes the result to unit Frobenius norm. Each trial uses the same generated input for all four methods. The script sets `rng(0, 'twister')` for reproducible random draws; recorded times vary between runs.

The figure shows mean error against cumulative mean recorded CPU time and mean error against iteration, with shaded minimum-to-maximum ranges across trials. Both plots use logarithmic error axes. Cyclic curves are blue, Jacobi-G curves vermillion, Jacobi-G-max curves black, and gain-greedy curves teal, with solid lines in both panels. The iteration panel includes the initial error as its first plotted point. Legends use MATLAB's LaTeX interpreter.

With `savebool = true`, the script writes `.fig` files and 600-DPI PNGs to `figs/`. Filenames include the script name, dimension, and noise level. Rerunning the same configuration overwrites those outputs. Existing figures may reflect earlier code or parameter settings.

## Reopen and export figures

Edit an existing figure without rerunning the experiment:

```matlab
fig = openfig(fullfile('figs', 'exp_compare_baseline_nn50_sig1.fig'), ...
    'new', 'visible');
set(findall(fig, 'Type', 'legend'), 'Interpreter', 'latex');
```

Export the current figure:

```matlab
exportgraphics(gcf, 'filename.png', 'Resolution', 600);
```

Save an editable figure with its window enabled:

```matlab
set(gcf, 'Visible', 'on');
savefig(gcf, 'filename.fig');
```

## Files

```text
tensor-diag-gain-greedy/
├── README.md
├── diag_jacobi_cyclic.m
├── diag_jacobi_g.m
├── diag_jacobi_g_max.m
├── diag_jacobi_gain.m
├── jacobi_givens_pq.m
├── exp_compare_baseline.m
├── utils/
│   ├── apply_rotation123.m
│   ├── find_theta.m
│   ├── offdiag_fro_norm.m
│   └── plotMinMaxShade.m
├── figs/
└── old/                          # Archived code, not needed by active methods
```

## Reference

Jacobi-G and Jacobi-G-max are discussed by Li, Usevich, and Comon in [Globally convergent Jacobi-type algorithms for simultaneous orthogonal symmetric tensor diagonalization](https://arxiv.org/abs/1702.03750). The rotation helper `utils/find_theta.m` includes a reference for the third-order angle calculation.
