# Two-track validation protocol for the N=728 diffusive fields (version 2, final)

Date: 2026-12-14. Status: **final, approved 2026-12-14** by the author. Supersedes the draft file, kept unchanged. `se_n4p0_Re1000_N728_diffusive`
(`ext1`) is classified `accepted_a_posteriori`; the promotion record is
`05_dataset/data_diffusive_N728/_promotion_a_posteriori_n4_N728_2026-12-14/`.
Applies identically to every geometry (n=2, n=4, n=8); no geometry receives a
favourable treatment.

## 1. Premise checked in the code

`generate_campaign_b_cases.py` runs the pre-relaxation phase at `U_PRE = 0.05`
with `nu_pre = U_PRE (N-1) / Re`, so the Reynolds number, the geometry and the
moving-wall law are the same as in the final phase; only the lattice Mach scale
changes. `switch_phase` then returns to the exact diffusive `U` and, with
`--scaled-init`, keeps the non-equilibrium stress rescaled by `(new_U/old_U)^2`:

> "At fixed Reynolds number the normalized velocity field is unchanged and the
> viscous stress scales as U^2, so the scaled pre-relaxed field is a physically
> consistent initial condition for the final (exact diffusive U) phase."
> (docstring of `switch_phase`, lines 246-251)

Conclusion: the pre-relaxation is a numerical initialization stage, not a
distinct physical regime. The a posteriori track below rests on this property;
it would not be justifiable if the pre-phase imposed different physics.

## 2. Documented deviation

Case `se_n4p0_Re1000_N728_diffusive` (n=4, Re=1000, N=728):

- pre-relaxation stopped at the 300000-step cap (`CONV_MAX_ITER`), with
  `pre_ru = 1.9204e-04` against `CONV_TOL = 1e-6`; `pre_converged = False`.
- The pre-phase residual oscillates between 1.6e-04 and 1.4e-03 over the last
  100000 steps, without monotone decay.
- The driver run then converged in the final phase (3276400 iterations).
- For comparison, the n=2 and n=8 parents reached `pre_converged = True`
  (pre_ru 1.33e-05 and 1.13e-05).

The original negative verdict is preserved, not reinterpreted:
`_archived_n4p0_Re1000_pre_cap_2026-12-05/` (protocol_invalid_preserved_uncertified)
and `_archive_pre_extension_n4_2026-12-14/` (audit rejected at
`R_u,max = 1.024975e-08`).

## 3. Classification

| status | meaning |
|---|---|
| `accepted_standard` | every condition of the original protocol, including `pre_converged = True` |
| `accepted_a_posteriori` | final steady state independently validated, initial deviation documented, all checks of Sec. 4 passed |
| `not_accepted` | final-state conditions not satisfied |

Current classification: n=4 N=256 and N=512 are `accepted_standard`. n=4 N=728
(`ext1`) is a **candidate** for `accepted_a_posteriori`; it is not accepted yet.

## 4. Cumulative checks for the a posteriori track

| check | requirement | n=4 N=728 ext1 |
|---|---|---|
| documented history | iters, phase log, pre-phase deviation | yes |
| independent residual | 10 consecutive 100-step windows below 1e-8 | passed (max 7.256142e-09) |
| observables | stable, no systematic drift | passed |
| integrity | SHA-256 and provenance | passed |
| start independence | short independent continuation from the saved field keeps residual and observables | passed (`ext2`, 50000 steps) |

The a posteriori status is granted only if the last check passes as well.

Result of the start-independence check (2026-12-14): `ext2` was continued from
`ext1` for 50000 steps at the same physical parameters. Its independent gate
gives `R_u,max = 6.712382e-09` (ext1: 7.256142e-09), integrity ok, observables
stable and no systematic drift. The relative spans of the integrated quantities
agree with ext1 to within a factor 1.2 (E_k 1.78e-07 vs 1.85e-07, D_core 9.41e-08
vs 9.27e-08, D_mask 4.22e-08 vs 3.62e-08, psi_max 1.91e-07 vs 1.91e-07). The final
state therefore reproduces independently of the initial pre-relaxation history.

All five cumulative checks are satisfied. The formal decision to create an
`accepted_a_posteriori` status remains separate and requires user approval; no
field has been promoted or relabelled.

## 5. Residual margin (diagnostic, not a new tolerance)

The strict criterion remains `R_u,max < 1e-8`. The margin
`M = 1 - R_u,max / 1e-8` describes how far a field lies below it:

| case | R_u,max | M |
|---|---|---|
| n=2 N=728 ext1 | 6.149366e-09 | 38.51 % |
| n=8 N=728 ext1 | 6.836006e-09 | 31.64 % |
| n=4 N=728 ext1 | 7.256142e-09 | 27.44 % |
| n=4 N=728 initial run | 1.024975e-08 | -2.50 % |

## 6. What is not claimed

- The initial n=4 run did not satisfy the standard protocol.
- `ext1` does not satisfy `pre_converged = True`; its `_meta` is unchanged and
  no field is relabelled by hand.
- A posteriori acceptance, if granted, is a separate decision with its own
  identifier and trace, not a retroactive positive verdict.
- Temporal certification is not spatial convergence; GCI/Richardson values
  remain indicative.

## 7. Evidence and hashes

- canonical parent field (unchanged): `a1b117e667b097f2b7c31bc9ad888553e5db610eadaddfc40e161bf08f36b4c8`
- parent result json (archived): `50e7a7eb695bb12cb4e44552f00535ef76a0ac1cdf264213c167561026181724`
- initial independent audit: `1b2b5d13567734be9dcf08f5a434fa8f42e0c9a5b8267e125167da5de12b4502`
- ext1 field: `7411df07e7da85c7555c71de10213cabd8cc2706a86efd0a47f1e547b36e99de`
- ext1 independent gate (robust_ok, protocol_ok false): `audit_n4_N728_ext1_auto.json`
- ext2 field (50000-step continuation of ext1): `264ba2d52bdc2e489a30b5ebd89647487904787c3768cbd32e911b285d657672`
- ext2 independent gate (robust_ok, protocol_ok false, R_u,max 6.712382e-09): `audit_n4_N728_ext2_auto.json` (file hash `e2e42c7f1943f0aeb250642d137271989c4083822a0a7a9c455ceed326abab1c`)
