# Campaign-B `_ext1` promotion evidence (2026-12-06)

This folder documents the promotion of the two `Re=1000`, `N=728`
continuations (`n=2` and `n=8`) to canonical status.  It contains no raw
`.npz` fields: only the gate reports, audits, hashes, manifests and the
provenance matrix.

## Two identifiers are kept distinct

* `se_n2p0_Re1000_N728_diffusive` / `se_n8p0_Re1000_N728_diffusive`:
  the original archived fields.  Their audit was negative, they remain
  `accepted=False`, and they are byte-identical to the pre-extension archive.
* `se_n2p0_Re1000_N728_diffusive_ext1` / `se_n8p0_Re1000_N728_diffusive_ext1`:
  the verified continuations.  They carry `status="accepted"` in their
  provenance and are the fields selected by `campaign_b_high_resolution.py`.

Selection in the analysis scripts reads each case's canonical
`*.robust_provenance.json` (`status == "accepted"`) and treats an explicit
`accepted=False` in `manifest_campaign_b.csv` as a veto.  The original files
are never renamed, moved or overwritten.

## Independent gate results

| case | iterations | `R_u,max` (10 x 100) | `dU_max` streamwise | `dU_max` vector | streak |
|---|---:|---:|---:|---:|---:|
| `n=2`, `Re=1000`, `N=728` | 3,916,800 | 6.149e-9 | 8.743e-11 | 8.744e-11 | 1453 |
| `n=8`, `Re=1000`, `N=728` | 3,292,700 | 6.836e-9 | 1.313e-10 | 1.316e-10 | 1338 |

Both fields satisfy `R_u < 1e-8` on ten consecutive 100-step windows.  The
historical acceptance diagnostic remains the streamwise `dU_max`; the
vector-valued variant was evaluated only for these two continuations and
agrees with the scalar one to better than `7e-12` in absolute value.

## Contents

* `PROMOTION_MANIFEST.json`, `POST_PROMOTION_INVENTORY.json`,
  `SHA256SUMS.txt` -- promotion record and post-promotion hashes.
* `gate_ext1_reports.json`, `ext1_integrity_and_audits.json`,
  `dumax_ext1_report.json`, `audit_ext1_*.json` -- gate and audit evidence.
* `result_*_ext1.json`, `*_ext1.robust_provenance.json`,
  `*_ext1_history.json` -- per-case results, provenance and window history.
* `manifest_campaign_b.csv` -- five-row manifest (three originals + two
  `_ext1` continuations).
* `pre_extension_ARCHIVE_MANIFEST.json` -- hashes proving the originals were
  not modified.
* `provenance/PROVENANCE_MATRIX.md`, `provenance_fields.csv`,
  `provenance_items.csv` -- field-level provenance of the manuscript claims.

## Field hashes (raw fields are not distributed)

| case | SHA-256 of saved field |
|---|---|
| `se_n2p0_Re1000_N728_diffusive_ext1` | `1b344b3da712957c265a6b8664a7a689e046d29083cdd240391e66d35581c573` |
| `se_n8p0_Re1000_N728_diffusive_ext1` | `b270a1e8cd5dd610df9fec7833d77970f7b3c2b98f8104c2550edf199ea82635` |

Generated 2026-12-06.
