# SCREEN: A General Reconstruction Method for Multidimensional Sparse Sampling NMR

[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
![MATLAB](https://img.shields.io/badge/MATLAB-code-orange.svg)
[![Paper](https://img.shields.io/badge/J._Phys._Chem._Lett.-2021-green.svg)](https://doi.org/10.1021/acs.jpclett.1c03063)

![SCREEN overview](https://github.com/EricLin1993/SCREEN/assets/52909835/bbe305b3-88a3-4226-aa34-294c4cefddf7)

**SCREEN** is a general method for fast, high-resolution reconstruction of multidimensional **sparse sampling** nuclear magnetic resonance (NMR) data. Sparse sampling shortens multidimensional NMR experiments by acquiring only a fraction of the data points, but the full spectrum must then be recovered by a reconstruction algorithm. Existing methods are typically designed for Fourier NMR only (chemical shifts and *J* couplings); reconstruction is much harder for Laplace NMR (relaxation and diffusion), whose inversion is ill-posed.

Based on compressed sensing (CS) with a comprehensive sparsity constraint and an efficient optimization algorithm, SCREEN handles all three cases within one framework:

- **pure Fourier NMR** (e.g., non-uniformly sampled 2D spectra),
- **mixed Fourier–Laplace NMR** (e.g., DOSY and other chemical-shift-resolved relaxation/diffusion experiments), and
- **pure Laplace NMR** (e.g., 3D T1–T2–D relaxation/diffusion correlation).

This repository provides the MATLAB implementation of SCREEN and scripts to reproduce the examples in the paper.

## Features

- One solver for Fourier, mixed Fourier–Laplace, and Laplace sparse sampling NMR.
- Works with an explicit kernel **matrix** or with a matrix-free **operator** (e.g., an undersampled Fourier operator), so large problems can be solved without forming the full matrix.
- Supports **complex-valued** data and an optional **non-negativity** constraint (for Laplace spectra).
- Uses the truncated Newton interior-point method (TNIPM) of Kim *et al.* as the core optimizer.
- SVD-based compression (`IPSVDCompress.m`) to accelerate large Laplace inversions.

## Requirements

- MATLAB (no additional toolboxes are required).

## Getting Started

1. Download this repository (green **Code** button → **Download ZIP**, or `git clone https://github.com/EricLin1993/SCREEN.git`).
2. In MATLAB, change the current folder to the repository folder.
3. Run one of the example scripts below (open it and click **Run**, or type its name in the Command Window).

### Example scripts

| Script | Description | Data |
|---|---|---|
| [`PFNMR_SCREEN.m`](PFNMR_SCREEN.m) | **Pure Fourier NMR**: 2D spectrum reconstructed from 25% randomly non-uniformly sampled data, compared with the fully sampled spectrum | `Ny_Nz.mat` |
| [`PLNMR_SCREEN.m`](PLNMR_SCREEN.m) | **Pure Laplace NMR**: 3D T1–T2–D distribution reconstructed with SCREEN | `PureLapalceNMRData.mat` |
| [`PLNMR_3D_ITAMeD.m`](PLNMR_3D_ITAMeD.m) | Same 3D Laplace dataset reconstructed with 3D-ITAMeD (FISTA), for comparison with SCREEN | `PureLapalceNMRData.mat` |

## Using SCREEN on Your Own Data

SCREEN solves

$$
\min_{x}\ \lVert Kx - s \rVert_2^2 + \lambda \lVert x \rVert_1 \quad (\text{optionally subject to } x \ge 0),
$$

where $K$ is the sampling/kernel operator, $s$ is the acquired (sparsely sampled) data, and $x$ is the spectrum to be reconstructed. All inputs are passed in a struct:

```matlab
ParaIn.K           = K;          % kernel: a matrix, or an operator object such as Fu_downsample
ParaIn.KMatrixYes  = 1;          % 1 if K is a matrix, 0 if K is an operator
ParaIn.KSize       = size(K);    % [number of measurements, number of unknowns]
ParaIn.KComplexYes = 0;          % 1 for complex-valued data (e.g., Fourier NMR), 0 for real
ParaIn.s           = s / max(s); % normalized acquired data (column vector)
ParaIn.lambda      = 0.01;       % regularization parameter (default 0.1)
ParaIn.nonneg      = 1;          % 1 to enforce non-negativity (Laplace NMR), 0 otherwise
ParaIn.rel_tol     = 1e-5;       % relative tolerance (default 1e-5)

ParaOut = SCREEN(ParaIn);
x = ParaOut.x;                   % reconstructed spectrum (vectorized)
```

For multidimensional Laplace NMR, build the kernel as a Kronecker product of the 1D kernels (e.g., `K = kron(K3, kron(K2, K1))`) and, for large problems, compress it first with `[K, s] = IPSVDCompress(K, s, n)`. See `PLNMR_SCREEN.m` for a complete example.

## Repository Structure

```
SCREEN/
├── SCREEN.m               main SCREEN reconstruction function
├── PFNMR_SCREEN.m         example: pure Fourier NMR (2D NUS)
├── PLNMR_SCREEN.m         example: pure Laplace NMR (3D T1–T2–D)
├── PLNMR_3D_ITAMeD.m      comparison: 3D-ITAMeD (FISTA) on the same Laplace data
├── IPSVDCompress.m        SVD compression of large inverse problems
├── l1_ls.m                TNIPM solver (Kim et al.)
├── l1_ls_nonneg.m         TNIPM solver with non-negativity constraint (Kim et al.)
├── fista.m                FISTA solver used by the 3D-ITAMeD comparison
├── @Fu_downsample/        undersampled 2D Fourier operator
├── 2DFT_Toolbox/          normalized 2D FFT helpers
├── Ny_Nz.mat              example data: 2D Fourier NMR
└── PureLapalceNMRData.mat example data: 3D Laplace NMR
```

## Citation

If you use this code in your research, please cite:

E. Lin, Z. Bai, Y. Yuan, Z. Chen, Y. Yang, Y. Huang, and Z. Chen, "A general reconstruction method for multidimensional sparse sampling nuclear magnetic resonance spectroscopy," *The Journal of Physical Chemistry Letters*, vol. 12, no. 43, pp. 10622–10630, 2021. doi: [10.1021/acs.jpclett.1c03063](https://doi.org/10.1021/acs.jpclett.1c03063)

```bibtex
@article{Lin2021SCREEN,
  author  = {Lin, Enping and Bai, Zhemin and Yuan, Yifei and Chen, Zhiwei and Yang, Yu and Huang, Yuqing and Chen, Zhong},
  title   = {A General Reconstruction Method for Multidimensional Sparse Sampling Nuclear Magnetic Resonance Spectroscopy},
  journal = {The Journal of Physical Chemistry Letters},
  volume  = {12},
  number  = {43},
  pages   = {10622--10630},
  year    = {2021},
  doi     = {10.1021/acs.jpclett.1c03063}
}
```

The core optimizer is based on the truncated Newton interior-point method; please also cite:

S.-J. Kim, K. Koh, M. Lustig, S. Boyd, and D. Gorinevsky, "An interior-point method for large-scale ℓ1-regularized least squares," *IEEE Journal of Selected Topics in Signal Processing*, vol. 1, no. 4, pp. 606–617, 2007. doi: [10.1109/JSTSP.2007.910971](https://doi.org/10.1109/JSTSP.2007.910971)

## Related Projects

- [EDMILT](https://github.com/EricLin1993/EDMILT): high-resolution reconstruction for multidimensional Laplace NMR.
- [GRIN-Toolbox](https://github.com/EricLin1993/GRIN): a versatile MATLAB toolbox (with GUI) for regularized inversion in NMR and MRI.
- [SpEMSK](https://github.com/EricLin1993/SpEMSK): self-navigated motion detection and spoke-reordering dynamic reconstruction for musculoskeletal 3D radial MRI (Medical Image Analysis, 2027).

## License

This project is released under the [Apache License 2.0](LICENSE). `l1_ls.m` and `l1_ls_nonneg.m` are adapted from the l1_ls package by K. Koh, S.-J. Kim, and S. Boyd and remain subject to their original terms.

## Contact

Feedback, bug reports, and research collaborations are welcome. Please open a [GitHub issue](https://github.com/EricLin1993/SCREEN/issues) or contact:

**Enping Lin, Ph.D.**
- Email: enpinglin2023@gmail.com
- Email: enpinglin@qq.com
