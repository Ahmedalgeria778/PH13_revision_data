# PH13 provenance matrix — Campaign B Re=1000 certification

Generated: 2026-12-06T18:36:40+01:00

The original fields and their negative A-005 audit are preserved
unchanged. The `_ext1` continuations are separate identifiers.

| Case | n | Re | N | SHA-256 (prefix) | Status | R_u,max | dU_max | Independent gate |
|---|---|---|---|---|---|---|---|---|
| se_n2p0_Re1000_N728_diffusive_ext1 | 2 | 1000 | 728 | `1b344b3da712…` | accepted | 6.149366e-09 | 1.294e-10 | accepted, protocol_ok, integrity_ok |
| se_n8p0_Re1000_N728_diffusive_ext1 | 8 | 1000 | 728 | `b270a1e8cd5d…` | accepted | 6.836006e-09 | 1.832e-10 | accepted, protocol_ok, integrity_ok |
| se_n2p0_Re1000_N728_diffusive | 2 | 1000 | 728 | `1b78a2341eb8…` | not accepted (A-005) | 1.021200e-08 | — | negative |
| se_n8p0_Re1000_N728_diffusive | 8 | 1000 | 728 | `d7f98567aaf8…` | not accepted (A-005) | 1.056447e-08 | — | negative |

## Reading rules

- The original and the `_ext1` continuation are distinct provenance items.
- `R_u` is the independent post-hoc measure over 10 consecutive 100-step windows.
- `dU_max` uses the historical code definition (`max|u_x-u_x_prev|`, 100 steps).
- `D_mask` support is kept non-uniform until the `M`/`M0` reconciliation is complete.
- Spatial convergence `256→512→728` is still open and is not implied here.
