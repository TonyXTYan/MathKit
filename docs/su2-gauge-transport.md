# Exact finite SU(2) transport and transition certificate

Bounded algebraic backend for #60. Distinct from the affine U(1) connection and continuous Lie algebra references. A rational unit quaternion has five homogeneous integers [a,b,c,d,s], s>0, a²+b²+c²+d²=s². The actual quaternion is (a+b i+c j+d k)/s, mapped to the complex SU(2) matrix

    [[a+bi, c+di], [-c+di, a-bi]] / s.

The matrix has unit determinant and is unitary. Unit quaternions q and −q are distinct SU(2) elements (the double cover of SO(3) is not used to identify their signs). Normalization divides by positive gcd; input and canonical intermediate magnitude cap is 2^26. Products use checked exact integer reference arithmetic within signed 128-bit bounds (four products at most 2^52 each). Denominators multiply and are reduced exactly. Even valid rational input paths can refuse if **any** intermediate canonical denominator exceeds cap. Repeated 3+4i over 5 is representable through 11 multiplications, but the 12th exceeds cap. No approximation or silent denominator truncation.

## Path and gauge convention

An edge [u,v,q] maps site u to site v. Undirected edge uniqueness is enforced; reverse orientation uses conjugation, the exact inverse because norm is one. Sites are zero-based integers 0–15 in **all** ports, at most 64 edges, no self-edge. Paths have 1–33 vertices and must follow declared edges. A single vertex is the identity path even if isolated. Chronological propagation left-multiplies each next factor: transport from 0→1→2 is Q12 Q01, not Q01 Q12. Products generally do not commute (ij=k, ji=−k).

With local gauges g_u, each transformed oriented edge is g_v Q_uv g_u^-1. The path telescopes to g_end P g_start^-1. For a closed loop this is conjugation; its trace, 2 times the scalar quaternion coordinate, is invariant. Trace is returned only for closed loops (null/None/nothing for open paths); it does not certify full connection gauge equivalence. Exact certificate replays transformed edges and independently compares endpoint conjugation; it refuses if either path or expected expression exceeds the cap. All supplied edges and gauges (including unused) must be valid and all referenced sites have gauges. Reverse orientation, retraced path, loop-product order and nontrivial conjugation are ordinary exact fixtures.

Transition cocycle accepts q_ab, q_bc, q_ac and compares q_bc q_ab with q_ac after canonical normalization. Inconsistent but unit inputs return false, not an invalid-domain error. This checks a supplied triple overlap composition, not global bundle triviality, topological classification or existence of a smooth connection.

## APIs and validation

JS su2Multiply, su2Inverse, su2Transport, su2GaugeCertificate, su2Cocycle under the geometry barrel; Python/Rust/Julia snake_case equivalents; Wolfram SU2Multiply/Inverse/Transport/GaugeCertificate/Cocycle. Exact integer tuples are returned and are reusable as inputs; closed trace is a reduced rational pair. Path result exposes ordered factors, step count, closed and trace. Gauge certificate includes original/transformed paths, transformed edges, expected endpoint expression and booleans. No arbitrary code evaluation.

Independent SymPy matrix multiplication/conjugate transpose and exact matrix-coordinate recovery verifies products, inverse, path, gauges, traces, factors and cocycle; checked-in fixtures regenerated only with --write, default is read-only check. Lean uses exact rational quaternion coordinates (homogeneous input normalization/caps are separate runtime checks). Actual Hamilton product, inverse/conjugation, norm multiplicativity, unit closure, associativity, cyclic trace, reverse path identity, gauge composition and recursive endpoint covariance, conditional unit inverses, cocycle checker and structural path-shape/termination proofs. No formal machine-integer bound theorem or full smooth bundle/Chern theorem. Wolfram source with ReportSucceeded process exit provided, runtime unavailable/unrun. Tiny bounded exact branchy algebra, no GPU/SIMD claims.
