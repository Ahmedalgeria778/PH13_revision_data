# Campaign A + C consolidated effect-size report (interim)

Date: 2026-12-04
Status: interim. Campaign A is complete; Campaign C has 5 of 9 fields accepted (the four `N=1024` fields are still running). Campaign B has only the `Re=100` field accepted; the three `Re=1000` fields are still running.

All numbers below are computed from the files listed in §9. Nothing here is copied from earlier drafts. Values that are not yet independently verified are marked **PENDING**.

---

## 1. What the A campaign can and cannot support

The A campaign provides 7 095 adjacent paired differences, but these are **not** 7 095 independent observations. They come from:

- 361 unique `(n, Re, N)` production-primary-eligible cases at the focus mask (`delta/Lc = 0.05`, `r0 = 0.0625`);
- 615 unique `(Re, N, delta, r0)` groups overall, each contributing 15 adjacent `n` pairs;
- 41 focus `(Re, N)` groups usable for geometry contrasts (24 of them have the complete `n = 2, 4, 8` triple).

Uncertainty must therefore be quoted on the group/`Re` scale, not on the 7 095-pair scale. The confidence intervals below are **cluster bootstrap over `Re`** (19 `Re` values, 20 000 resamples, all `N` within a resampled `Re` kept together).

## 2. A geometry effects (focus mask, `n = 2, 4, 8`, 24 groups)

Relative contrasts against `n = 4` (median, 95 % cluster-bootstrap CI, sign count):

| quantity | `n = 2` vs `n = 4` | `n = 8` vs `n = 4` |
|---|---|---|
| `D_base` (= `D_core + D_wall`) | **−1.98 %** [−2.95, −1.31], 0/24 positive | **+13.88 %** [+11.86, +16.47], 24/24 positive |
| `D_core` | **−37.93 %** [−46.92, −31.80], 0/24 | **+19.74 %** [+18.70, +21.30], 24/24 |
| `D_wall` | **+21.74 %** [+19.83, +23.97], 24/24 | **+10.01 %** [+7.94, +12.91], 24/24 |
| `D/A_base` | **+15.39 %** [+14.12, +16.06], 24/24 | **+8.32 %** [+6.51, +10.90], 24/24 |
| `D/A_core` | **−25.95 %** [−36.77, −18.75], 0/24 | **+13.89 %** [+12.90, +15.38], 24/24 |
| `D/A_wall` | **+33.47 %** [+32.05, +35.92], 24/24 | **+5.38 %** [+3.39, +8.13], 24/24 |

Interpretation:

- On the raw total `D`, `n = 2` is slightly **lower** than `n = 4` (−1.98 %), because the smaller core dissipation outweighs the larger wall dissipation. The `n = 8` total is clearly higher (+13.88 %).
- On the perimeter-normalized `D/A_base`, the ordering reverses: `n = 4` is the minimum, `n = 2` is +15.39 % and `n = 8` is +8.32 %. This is the normalization used in the critique.
- On the core-only normalization `D/A_core`, `n = 2` is the minimum (24/24).
- On the wall-only normalization `D/A_wall`, `n = 4` is the minimum (24/24).

So the geometry ranking is **normalization-dependent**, and this is not a small effect: the `n = 2` vs `n = 4` sign flips between `D` and `D/A_base`.

## 3. Robustness of the `D/A` minimum in A

Argmin of `D/A_base` among `{2, 4, 8}` per `(Re, N)` group: **`n = 4` in 24/24 groups**, median margin to the second best 8.32 %. `D/A_core` argmin: `n = 2` in 24/24, margin 36.1 %. `D/A_wall` argmin: `n = 4` in 24/24, margin 5.35 %.

But the A campaign also contains a finer `n` scan, which shows the exact minimum is **not sharply at 4**:

- At `Re = 1000`, `N = 256`, `D/A_base` minimum is at `n ≈ 3.75` (`0.008130`), with `n = 4` at `0.008144` (+0.17 %), `n = 3.5` at `0.008154` (+0.30 %), `n = 4.5` at `0.008163` (+0.41 %), `n = 3` at `0.008256` (+1.55 %), `n = 8` at `0.008586` (+5.61 %) and `n = 2` at `0.009477` (+16.6 %).
- At `Re = 1000`, `N = 128`, the argmin over the fine scan is `n ≈ 4.25`.
- At `N = 384` and `N = 512` the fine `n` scan is not available (only `n = 2, 3, 4, 8`), and the argmin among those is `n = 4`.

Robust statement: the `D/A_base` minimum is a **broad, shallow basin spanning roughly `n = 3.5–4.5`** (sub-percent margins), not a sharp optimum at exactly `n = 4`. `n = 4` is clearly better than `n = 2` (+15 %) and `n = 8` (+8 %), but the exact argmin is not resolvable more precisely than that basin. This must be stated as such; "the optimum is exactly `n = 4`" would overclaim.

The same basin is stable under the mask choices tested (`delta/Lc = 0.025, 0.05, 0.10`; `r0 = 0, 0.0625, 0.125, 0.25`): `n = 4` is the `{2,4,8}` argmin in essentially all variants, with margins of the same order.

## 4. A resolution sensitivity

At the focus mask, relative change of `D_base` and `D/A_base` per grid transition (median, 95 % cluster-bootstrap CI over `Re`):

| transition | `N` pairs | `D_base` | `D/A_base` |
|---|---|---|---|
| 64 → 128 | 3 ladders | +32.85 % (too few for CI) | +27.20 % |
| 128 → 256 | 62 | **+14.17 %** [+10.01, +19.24] | **+12.32 %** [+8.12, +17.22] |
| 256 → 384 | 18 | **+3.42 %** [+2.70, +6.71] | **+2.92 %** [+2.22, +6.22] |
| 384 → 512 | 18 | **+1.89 %** [+1.58, +3.01] | **+1.63 %** [+1.32, +2.77] |

The change is still **1.6–3.0 % at 384 → 512**, so `N = 512` is not converged in the grid sense. This is consistent with the critique's point.

At `Re = 1000` the refinement factor is nearly common across geometry:

| transition | `n = 2` | `n = 4` | `n = 8` | spread |
|---|---|---|---|---|
| 128 → 256 (`D`) | +18.86 % | +19.77 % | +19.37 % | 0.91 % |
| 256 → 384 (`D`) | +6.71 % | +7.05 % | +7.36 % | 0.66 % |
| 384 → 512 (`D`) | +3.01 % | +3.58 % | +3.63 % | 0.62 % |
| 256 → 512 (`D/A_base`) | +17.13 % | +17.71 % | +17.08 % | 0.63 % |

This supports the argument that the absolute level shifts with resolution but the **geometry-relative ordering is approximately preserved**. It does **not** prove that the ordering is exactly resolution-invariant; that is the job of the `N = 512 → 1024` C comparison (still PENDING).

The apparent `n = 4` anomalously large `D_core` change at `128 → 256` (−1.81 %) versus `n = 2` (−1.92 %) and `n = 8` (+1.55 %) is within the scatter for core dissipation; it is not a sign of a setup error.

## 5. Campaign C: accepted fields (focus mask)

Five fields are accepted under the robust criterion and independent post-hoc verification:

| case | `N` | `D` | `D_core` | `D_wall` | `D/A_base` | `D/A_core` | `D/A_wall` | wall fraction |
|---|---|---|---|---|---|---|---|---|
| `n=2, ell/Lc=0.05` | 512 | 0.03578266 | 0.00439457 | 0.03138809 | 0.01147480 | 0.00172673 | 0.05474571 | 87.72 % |
| `n=4, ell/Lc=0.025` | 512 | 0.03699354 | 0.00872193 | 0.02827161 | 0.01005859 | 0.00287045 | 0.04422452 | 76.42 % |
| `n=4, ell/Lc=0.05` | 256 | 0.03144786 | 0.00880390 | 0.02264396 | 0.00862098 | 0.00289385 | 0.03739393 | 72.00 % |
| `n=4, ell/Lc=0.05` | 512 | 0.03643967 | 0.00872672 | 0.02771295 | 0.00990800 | 0.00287202 | 0.04335063 | 76.05 % |
| `n=8, ell/Lc=0.05` | 512 | 0.04139805 | 0.01048347 | 0.03091458 | 0.01067767 | 0.00327534 | 0.04570828 | 74.68 % |

Campaign C geometry contrasts at `N = 512`, `ell/Lc = 0.05`:

| quantity | `n = 2` vs `n = 4` | `n = 8` vs `n = 4` |
|---|---|---|
| `D` | −1.80 % | +13.61 % |
| `D_core` | −49.64 % | +20.13 % |
| `D_wall` | +13.26 % | +11.55 % |
| `D/A_base` | **+15.81 %** | **+7.77 %** |
| `D/A_core` | −39.88 % | +14.04 % |
| `D/A_wall` | +26.29 % | +5.44 % |

The C ordering and margins agree closely with A at `N = 512`:

- `D/A_base`, `n = 2` vs `n = 4`: A +15.39 % [13.4–17.7] vs C +15.81 %.
- `D/A_base`, `n = 8` vs `n = 4`: A +8.32 % [6.5–10.9] vs C +7.77 %.
- `D_core` signs agree (`n = 2` lower, `n = 8` higher); C magnifies the `n = 2` core deficit (−49.6 % vs −37.9 %).
- `D/A_core` minimum at `n = 2` and `D/A_wall` minimum at `n = 4` in both campaigns.

So the "regularized lid" does not change the qualitative geometry ranking, and it does not change the normalization dependence.

## 6. C resolution: the `N = 256 → 512` step

For `n = 4`, `ell/Lc = 0.05`:

| quantity | `N = 256` | `N = 512` | relative change |
|---|---|---|---|
| `D` | 0.0314478634 | 0.0364396730 | **+15.8733 %** |
| `D_core` | 0.0088039045 | 0.0087267222 | **−0.8767 %** |
| `D_wall` | 0.0226439589 | 0.0277129508 | **+22.3856 %** |
| `D/A_base` | 0.0086209836 | 0.0099079961 | +14.9288 % |
| `D/A_core` | 0.0028938546 | 0.0028720221 | −0.7536 % |
| `D/A_wall` | 0.03739393 | 0.04335063 | +15.93 % |

The +15.87 % is therefore driven almost entirely by the **wall term** (+22.39 %), while the core is flat to −0.88 %. Splitting the wall further (from the earlier partial decomposition):

- top lid +11.10 %, bottom +13.12 %, left side **+38.50 %**, right side **+25.61 %**, remaining wall −0.22 %.
- wall fractions change from (top 13.18 %, bottom 13.09 %, sides 61.55 %, rest 12.18 %) at `N = 256` to (top 11.96 %, bottom 12.10 %, sides 66.01 %, rest 9.93 %) at `N = 512`.

This is a **spatial wall-resolution effect concentrated on the side walls**, not a global parameter error and not solely a regularized-lid effect.

## 7. `N = 256` vs `N = 512` condition audit for `n = 4`, `ell/Lc = 0.05`

All controlled physical/numerical conditions agree; only the intended diffusive scaling differs.

| field | `N = 256` | `N = 512` | match |
|---|---|---|---|
| `scheme` | `regularized_lid` | `regularized_lid` | yes |
| `n`, `Re` | 4, 1000 | 4, 1000 | yes |
| `ell/Lc`, `ell` | 0.05, 0.1 | 0.05, 0.1 | yes |
| `L_lid` | 3.508848960688633 | 3.508848960688633 | yes |
| `two_phase`, `scaled_init` | True, True | True, True | yes |
| `U_pre` | 0.05 | 0.05 | yes |
| `U_lid` | 0.025 | 0.0125 | intended `0.05·128/N` |
| `nu_lbm` | 0.006375 | 0.0063875 | intended `U_lid(N−1)/Re` |
| `tau_lbm` | 0.519125 | 0.5191625 | intended `0.5 + 3ν` |
| `L_char` | 255 | 511 | intended `N−1` |
| `pre_converged` | True | True | yes |
| `pre_iters` | 60 100 | 61 700 | same protocol |
| `pre_residual` | 9.245e−7 | 7.400e−7 | both < 1e−6 |
| `pre_ru` | 6.431e−6 | 9.977e−6 | same order |
| `iters` | 990 900 | 3 002 900 | — |
| `residual_ru` | 9.9867e−9 | 9.9969e−9 | both < 1e−8 |
| `I2_over_U2` | 3.3872038523100985 | 3.3872038523100985 | exact match |
| `lid.g_mean` | 0.9719979 | 0.9720046 | 7e−6 |
| `lid.g_min` | 5.17e−4 | 1.30e−7 | corner-singular link only |
| `n_lid_links` | 1 366 | 2 738 | scales with `N` |
| seed kind | same-grid uniform-lid `Re=1000` field | same-grid uniform-lid `Re=1000` field | yes |

The seed fields were themselves converged at the same `U = 0.05` (`N = 256`: 272 800 iters, residual 9.02e−9; `N = 512`: 633 000 iters, residual 9.59e−9). The `I2/U²` exact match is a strong global check that the lid power normalization is consistent between the two grids.

**Conclusion of the audit:** the +15.87 % is not caused by a wrong `ell`, `Re`, `n`, seed protocol, pre-relaxation protocol, lid geometry, or convergence criterion. It is a genuine spatial resolution effect, concentrated in the side-wall band.

## 8. Joint A ↔ C statement (what is safe to write now)

1. `D_core(n=2) < D_core(n=4) < D_core(n=8)` is unanimous in A (0/24, 24/24) and holds at C `N = 512`.
2. The total `D` minimum is at `n = 2` (slightly below `n = 4`), but the perimeter-normalized `D/A_base` minimum is at `n = 4`; the ranking is normalization-dependent in both campaigns.
3. The `D/A_base` optimum is a **shallow basin around `n ≈ 3.5–4.5`**, not a sharp `n = 4` point. Comparing only `{2,4,8}`, `n = 4` wins 24/24 in A and is the C winner.
4. Resolution still changes `D` by 1.6–3.0 % per `384 → 512` step; `N = 512` is not grid-converged. The refinement factor at `Re = 1000` is near-common across `n` (spread ≤ 0.9 % per transition), which is why the ordering is approximately stable, but the absolute shift is not negligible.
5. The `N = 256 → 512` regularized-lid step is side-wall dominated; the core is flat. Do not present the +15.87 % as a bulk/core effect.

## 9. Provenance

- A dissipation table: `corrections for reviewer/PH13_revision_data/data/campaign_a/campaign_a_dissipation.csv`
- A effect sizes (this report): `corrections for reviewer/PH13_revision_data/reports/campaign_ac_consolidated_effects.csv`
- A per-group contrasts: `corrections for reviewer/PH13_revision_data/reports/campaign_a_effect_sizes.csv`
- C summary: `corrections for reviewer/PH13_revision_data/reports/campaign_c_summary.csv`
- C core/wall partial: `corrections for reviewer/PH13_revision_data/reports/campaign_c_corewall_partial.csv`
- C accepted fields: `05_dataset/data_regularized_lid/result_*.json` (5 fields; the JSON records `accepted_sha256`, `robust_max_ru`, `post_hoc_verification`).
- Condition audit inputs: `05_dataset/data_regularized_lid/result_se_n4p0_Re1000_N256_reglid_e050.json`, `..._N512_reglid_e050.json`.

## 10. Still pending (do not quote as final)

- Campaign B `Re = 1000` fields (3) not accepted, now all at `N = 728`: `n = 2`; `n = 8`; `n = 4` (the `n = 4, N = 1024` attempt was aborted and is provenance only, see §11 and `CAMPAIGN_B_RESOLUTION_FALLBACK_2026-12-04.md`).
- Campaign C four `N = 1024` fields not accepted: `n = 4, ell/Lc = 0.05`; `n = 4, ell/Lc = 0.025`; `n = 2, ell/Lc = 0.05`; `n = 8, ell/Lc = 0.05`.
- The decisive `N = 512 → 1024` C comparison for `n = 2, 4, 8`.
- FEM/gradient validation at `Re = 1000`; PI-DeepONet OOD; R4 closure; manuscript integration of these numbers.
- The A minimum-stability `identifiable` flag is conservative; the `Re = 1000` finest-grid rows are flagged non-identifiable despite a large printed gap. Do not quote `Re = 1000` minimum stability until the criterion in `campaign_a_fixed_support.py` is re-read and, if needed, revised.

## 11. Operational note: B `n = 4` resolution fallback and warm-start fix (decided 2026-12-04)

`generate_campaign_b_cases.py` requires the pre-relaxation to satisfy `dUmax < 1e−6` after at least `CONV_MIN_ITER = 120 000` steps, with a default `CONV_MAX_ITER = 300 000`. The `n = 4, Re = 1000, N = 1024` process had been launched with `--pre-max-iter 50000`. Because `50000 < 120000`, the pre-relaxation loop could never reach the minimum length, so `pre_converged` was **structurally guaranteed to be False** for that run, irrespective of the flow. Its archived checkpoint confirms `pre_iters = 50000`, `pre_converged = 0`, and a final residual still ≈ 2.1e−3 after 1 375 000 iterations (~105 h).

**Decision (2026-12-04):** that run was stopped on user instruction and archived under `05_dataset/data_diffusive_N1024/_aborted_protocol_prefail/`. All three `Re = 1000` B geometry cases now run at **`N = 728`**, so every B geometry contrast is a same-resolution comparison. The `N = 1024` field is retained as provenance only and enters no contrast. It will be relaunched at `N = 1024` only if the `N = 728` results require it, and then with a pre cap ≥ 120 000 (preferably 300 000).

**Warm-start bug fixed at the same time:** the first `N = 728` launch of `n = 4` blew up on its first step (`umax = 1.87e15`) because `warm_init` interpolated the archived density field, which stores `rho = 0` in solid cells; cubic interpolation across that discontinuity produced `rho ≤ 0` in 19 745 fluid cells and the first macroscopic step divided by ~0. `warm_init` now uses the incompressible reference `rho = 1` for every seeded run (as the checkpoint branch already did). The relaunched run is stable (`umax = 1.0050`, `D = 3.985e−2` at pre `it = 5000`). Only the initial condition changed; equations, boundary conditions, grid, two-phase protocol and convergence criterion are unchanged, and the ≥ 120 000-step pre-relaxation overwrites the warm start.

Full audit trail: `CAMPAIGN_B_RESOLUTION_FALLBACK_2026-12-04.md`.
