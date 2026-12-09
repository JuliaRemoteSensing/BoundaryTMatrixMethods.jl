# Changelog

All notable changes to this project are documented here.

## [0.1.0] - 2026-12-09

### Added

- `SVM`, `PMM`, and `PMMGuidedIITM` solver structs implementing
  `TransitionMatrices.AbstractFixedSolver` and dispatching
  `TransitionMatrices.transition_matrix`, enabling direct composition with
  `ClusterTMatrix`, `export_tmatrix`, and post-processing utilities.
- Targets `TransitionMatrices.jl` `v0.8` (`riccatibessel*`, `AbstractFixedSolver`, `ClusterTMatrix`).
- `svm_tmatrix`, `pmm_tmatrix`, `boundary_residual`, `projected_boundary_residual`,
  `diagnose_pmm_applicability`, `auto_tmatrix`, `residual_corrected_iitm`, and
  `pmm_guided_iitm`.
