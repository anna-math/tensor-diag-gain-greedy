# Tensor diagonalization with gain-greedy Jacobi rotations

MATLAB implementations of Jacobi methods for approximately diagonalizing real, symmetric third-order tensors. The experiment compares cyclic selection, threshold-based Jacobi-G, Jacobi-G-max, and gain-greedy selection.

## Methods

Each iteration selects a pair `(p, q)`, computes a rotation from its `2 × 2 × 2` subtensor, and applies the same orthogonal transformation along all three modes. All active solvers use `jacobi_givens_pq`, which updates only the affected slices instead of multiplying by a dense rotation matrix.

For the current tensor `A`, define the gradient score

$$
g_{ij}=\left|A_{iii}A_{iij}-A_{jjj}A_{jji}\right|,\qquad i < j.
$$

For symmetric tensors, `A(j,j,i) = A(i,j,j)`.

| Function | Pair selection |
| --- | --- |
| `diag_jacobi_cyclic` | Visits pairs cyclically in MATLAB's upper-triangular, column-major order. |
| `diag_jacobi_g` | Scans pairs cyclically and accepts a pair when its gradient score exceeds `epsilon = 2/(5*n)` times the Euclidean norm of all pair scores. This threshold coefficient is currently hardcoded. |
| `diag_jacobi_g_max` | Selects the largest gradient score among sampled pairs; the default evaluates all pairs. |
| `diag_jacobi_gain` | Selects the largest predicted increase in diagonal energy among sampled pairs, using vectorized gain evaluation. |

The angle optimizes the selected pair's diagonal energy. The gradient score measures a local directional derivative; gain-greedy evaluates the predicted improvement after optimizing the angle.

## Requirements and setup

Use MATLAB with `exportgraphics` support (R2020a or later for the experiment's PNG export). The active code uses built-in MATLAB operations and requires no external tensor toolbox.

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

paras = struct('maxiter', 100, 'tol', 1e-8, 'samplesize', n);
[T, mets] = diag_jacobi_gain(A, paras);

semilogy(0:numel(mets.objErrVec)-1, mets.objErrVec);
xlabel('Rotations');
ylabel('Off-diagonal Frobenius norm');
grid on;
```

Replace `diag_jacobi_gain` with another function from the methods table to compare selection rules.

## Baseline experiment

From the repository root, run:

```matlab
exp_compare_baseline
```

The current configuration uses `nn = 50`, `sig = 1`, `paras.maxiter = 10000`, and `numTrials = 20`. Edit the parameter block at the top of the script to change these values. Both maximum-based methods use all pairs by default.

With `savebool = true`, the script writes `.fig` files and 600-DPI PNGs to `figs/`. Filenames include the script name, dimension, and noise level. Rerunning the same configuration overwrites those outputs. Existing figures may reflect earlier code or parameter settings.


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
