# Lecture notebooks

Interactive examples for *Numerical Methods for Elliptic Equations*. Most examples run on the [course JupyterLite site](https://michaelneunteufel.github.io/2026_WS_numerical_methods_elliptic_problems/lab/index.html?path=index.ipynb) or in a local JupyterLab installation. The [Chapter 6 implementation notebooks](ch06_implementation/README.md) and [Exercise sheet 4 programming tasks](../exercises/README.md#exercise-sheet-4) require a local installation with a C++ compiler. See [Getting started](../getting-started/README.md).

Run code cells in order. Before working through the examples, use the [NGSolve and WebGUI check](00_ngsolve_test.ipynb) to verify that a triangular mesh is displayed.

## Lecture 1 — October 7, 2026

[Motivation examples from Chapter 1](VO_2026_10_07/index.ipynb):

- [Mass and heat transfer](VO_2026_10_07/01_mass_and_heat_transfer.ipynb)
- [Minimal surfaces and membranes](VO_2026_10_07/02_minimal_surface_and_membrane.ipynb)
- [The biharmonic plate](VO_2026_10_07/03_biharmonic_plate.ipynb)
- [Linear elasticity](VO_2026_10_07/04_linear_elasticity.ipynb)
- [Incompressible flow](VO_2026_10_07/05_incompressible_flow.ipynb)
- [Magneto-quasistatics](VO_2026_10_07/06_magneto_quasistatics.ipynb)

## Lecture 3 — October 14, 2026

[Laplace problem discretization with linear finite elements](VO_2026_10_14/01_simple_laplace.ipynb)

## Lecture 4 — October 21, 2026

[Friedrichs, Poincaré, and trace constants](VO_2026_10_21/01_sobolev_constants.ipynb)

Experiments with shrinking Dirichlet boundary parts, volume and boundary measurements, a single fixed finite element vertex, and the trace constant on thin rectangles.

## October 29, 2026 — Boundary data

[Boundary data: lifting, mixed conditions, and the Neumann kernel](VO_2026_10_29/01_boundary_data.ipynb)

Examples from Chapter 4: nonhomogeneous Dirichlet data and liftings, combined Dirichlet–Neumann–Robin conditions, and compatibility and mean constraints for pure Neumann problems. The convection examples compare a coarse Galerkin breakdown with a divergence-free field and show how strong convection creates an outflow boundary layer.

## November 5, 2026 — Finite element approximation and error estimates

- [Interpolation and Galerkin approximation](VO_2026_11_05/01_interpolation_and_galerkin.ipynb): nodal interpolation, best approximation in energy, and first- and second-order error decay.
- [Why does shape regularity matter?](VO_2026_11_05/02_shape_regularity.ipynb): interpolation on a flattening triangle and the different geometric assumptions in the energy and L2 estimates.
- [Convergence near a reentrant corner](VO_2026_11_05/03_corner_singularity.ipynb): an exact singular solution on an L-shaped domain and the roles of primal and dual regularity.
- [Inverse estimates and maximum-norm errors](VO_2026_11_05/04_inverse_estimates.ipynb): inverse norm ratios for a shrinking nodal hat and logarithmic maximum-error growth on two uniform triangulations.

Each notebook is self-contained and can be run in a fresh kernel.

## Chapter 6 — Finite element implementation

The [companion materials](ch06_implementation/README.md) connect reference basis functions, finite element spaces and assembly:

- [The linear triangle space](ch06_implementation/00_linear_triangle_space.ipynb): explicit P1 shapes and gradients, vertex numbering, the manuscript's element matrices, scatter-add and Dirichlet data.
- [From nodal elements to hierarchical high order](ch06_implementation/01_nodal_elements.ipynb): nodal and hierarchical coordinates, integrated Legendre functions, Dubiner bubbles, WebGUI views, shared-edge continuity and degree enrichment.
- [Assembly](ch06_implementation/02_assembly.ipynb): reference-to-physical gradients, local quadrature, assembly comparisons and mixed boundary data.

These notebooks compile a C++ extension. Download the complete `ch06_implementation/` directory, including `teaching_utils.py` and `cpp/`, and run each notebook from that directory in a fresh local Python kernel. NGSolve/Netgen with development headers and a compatible C++ compiler are required.

## November 25, 2026 — Linear solvers for finite element systems

- [Direct solvers and static condensation](VO_2026_11_25/01_direct_solvers.ipynb) explores conditioning, the effect of ordering on Cholesky fill-in, and the elimination and recovery of cell-interior coefficients.
- [Richardson iteration and conjugate gradients](VO_2026_11_25/02_iterative_solvers.ipynb) compares Richardson, CG and Jacobi-preconditioned CG, then shows how damped Jacobi affects smooth and oscillatory error modes.

## November 26, 2026 — Linear solvers for finite element systems

- [From Jacobi smoothing to a multigrid V-cycle](VO_2026_11_26/00_two_grid_and_multigrid.ipynb) shows how smoothing and coarse correction affect two error modes, then compares additive two-grid and multigrid preconditioning.
- [Point and patch preconditioners for Poisson's equation](VO_2026_11_26/01_patch_preconditioners.ipynb) compares point and vertex-patch corrections applied additively or successively and tracks iteration counts under mesh refinement.
- [A coarse space with one basis function](VO_2026_11_26/02_constant_mode.ipynb) tracks how correcting the constant mode affects the smallest eigenvalues and PCG iteration counts as the reaction coefficient decreases.
- [Choosing blocks for higher-order finite elements](VO_2026_11_26/03_high_order_blocks.ipynb) compares mesh-entity blocks and vertex patches as the polynomial degree increases, then tests multigrid and BDDC after static condensation.

## December 2, 2026 — A posteriori error estimation

- [From the matrix residual to the residual error estimator](VO_2026_12_02/01_residual_estimator.ipynb) checks the variational residual identity and visualizes the element and edge contributions to the estimator.
- [The Clément operator on a vertex patch](VO_2026_12_02/02_clement_operator.ipynb) computes patch averages and compares the resulting coefficients with nodal interpolation.

## December 3, 2026 — Error estimation and adaptive refinement

- [Gradient recovery and Galerkin enrichment](VO_2026_12_03/01_recovery_and_enrichment.ipynb) compares ZZ recovery with the hierarchical Galerkin estimator.
- [Goal-oriented versus primal adaptive refinement](VO_2026_12_03/02_goal_oriented_error.ipynb) compares the meshes and the error in a local average.
- [Dörfler marking and newest-vertex bisection](VO_2026_12_03/03_marking_and_bisection.ipynb) illustrates bulk marking and the bisections needed to restore conformity.
- [Residual-driven refinement on an L-shaped domain](VO_2026_12_03/04_adaptive_l_shape.ipynb) compares uniform and adaptive refinement near a reentrant corner.

## December 10, 2026 — Inexact and non-conforming Galerkin methods

- [Mass lumping at a boundary layer](VO_2026_12_10/01_mass_lumping_boundary_layer.ipynb) compares consistent and lumped reaction matrices on a one-dimensional layer.
- [Higher-order mass lumping on triangles](VO_2026_12_10/02_higher_order_mass_lumping.ipynb) examines the bubble-enriched quadratic triangle and uses its diagonal mass matrix for explicit wave propagation.
- [Dirichlet conditions by Robin penalization](VO_2026_12_10/03_robin_penalization.ipynb) compares temperature fields on a heated square plate for Dirichlet and Robin boundary conditions.
- [Crouzeix–Raviart elements](VO_2026_12_10/04_crouzeix_raviart.ipynb) compares the two temperature traces and shows the reconstructed heat flux with arrows and an edge comparison.

## December 17, 2026 — Finite volumes and discontinuous Galerkin methods

- [Finite volumes and SIP-DG in one dimension](VO_2026_12_17/01_fv_and_dg_in_1d.ipynb) verifies the degree-zero matrix equivalence and compares cell balance, boundary traces, and convergence for FV and higher-degree SIP-DG.
- [Penalty and coercivity in one-dimensional SIP-DG](VO_2026_12_17/02_penalty_and_coercivity.ipynb) uses SciPy to relate the penalty parameter to coercivity, conditioning, and the computed solution.

The examples accompany the [lecture notes](../script/README.md). Related tasks are listed under [Exercises](../exercises/README.md).

[Course overview](../index.ipynb)
