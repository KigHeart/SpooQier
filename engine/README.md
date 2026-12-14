# SpooQier numerical core

Dependency-free Rust primitives for checking orthonormal eigenspace frames and computing determinant-line Berry link phases, closed-loop holonomy, and plaquette phase.

The engine consumes frames produced by a material-specific Hamiltonian solver. It does not generate or claim DFT/Wannier band structures, material topological indices, or experimental performance. Full non-Abelian Wilson matrices and Chern-number workflows require additional validated mesh and gauge-handling layers.

Run the Rust test suite with cargo test.
