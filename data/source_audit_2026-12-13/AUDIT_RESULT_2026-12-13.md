# Audit des sources : Ghia, rotation rigide, divergence, aire (2026-12-13)

Lecture seule des sources originales. Copies et SHA-256 dans `SHA256SUMS.txt`.
Originaux : `GIRVD (revised)\02_LBM\baseline_ghia`, `06_physics\...`, `03_LBM_validation\curved_boundary`.

## 1. Table Ghia (supplément, tab:ghia) : VERIFIÉE après correction documentée

| Re | Grandeur | Table S | Source | Statut |
|---|---|---|---|---|
| 100 | L2(u), Linf(u), L2(v), Linf(v) | 5,06e-3 / 1,28e-2 / 6,75e-3 / 1,14e-2 | `ghia_validation_final_corrected.csv` | VERIFIÉ |
| 100 | 148 000 itérations | 148 000 | `ghia_validation_final_corrected.csv` | VERIFIÉ |
| 1000 | L2(u), Linf(u) | 9,60e-3 / 2,95e-2 | `ghia_validation_final_corrected.csv` (9,599e-3 / 2,948e-2) | VERIFIÉ |
| 1000 | L2(v), Linf(v) | 1,40e-2 / 2,81e-2 | `ghia_validation_final_corrected.csv` (1,396e-2 / 2,812e-2) | VERIFIÉ |
| 1000 | 794 000 itérations, résidu 9,64e-10 | idem | `ghia_re1000_final.csv`, `corrected` | VERIFIÉ |

Point à signaler : les valeurs publiées dans l'ancien `ghia_validation_final.csv` (1,41e-2 / 1,32e-2 / 2,12e-2) proviennent d'un run nominal plafonné à 200 000 itérations. La correction est documentée dans `02_LBM/baseline_ghia/PROVENANCE_CORRECTION.md` (2026-11-12) et référencée au supplément S9.3. L'ancien CSV n'a pas été écrasé. Le lecteur ne doit pas pouvoir confondre les deux : la note de provenance doit rester dans le dossier.

## 2. Table de rotation rigide (tab:rotation) : VERIFIÉE

Source : `06_physics/results_lowmach/lowmach_rotating_disk.csv`, script `03_LBM_validation/curved_boundary/run_rotating_disk_diffusive.py`.
- L2 9,35e-4 / 4,36e-4 / 2,52e-4 / 1,15e-4, Linf, U_lid, itérations, résidus : concordants.
- Ordres recalculés 1,88 / 1,90 / 1,93 : concordants.
- Le CSV `data/campaign_d/solid_body_rotation_validation.csv` (un cas) n'est pas la source de la table.

## 3. Divergence (supplément, l. 436–463)

- max |div| N=256, n=1,25, Re=1000 : 2,7239 (`divergence_256.csv`) : VERIFIÉ (2,72).
- « 1,67 » : max |div| N=128, n=1,25, Re=1000 : 1,6665 (`divergence_190.csv`) : VERIFIÉ.
- « médiane 1,31 → 2,43 » : VERIFIÉ, mais c'est la **médiane sur les 50 (ou 190) cas du maximum par cas** de |div u| : 1,3087 (N=190, `results_divergence/synthese.json`) et 2,4302 (N=256, `synthese_N256.json`). Ce n'est pas la médiane de |div u|, comme le laisse entendre le texte. **Libellé à corriger** (« médiane des maxima par cas »).
- « erreur d'aire 0,948 % » : VERIFIÉ. Valeur `area_rel_error_max = 0,0094791` (soit 0,948 %), `06_physics/rapports/chiffres_190.json`, produit par `06_physics/extraire_chiffres_papier.py` (maximum sur les 190 cas).
- ρ_min = 0,9954 : présent dans `data/final_supplement/physics_observables.csv` (n=1,25, N=128, Re=100) : VERIFIÉ, mais non étiqueté dans le texte.

## Conclusion

- Ghia : VERIFIÉ (ligne Re=1000 corrigée et documentée).
- Rotation : VERIFIÉE.
- Divergence : VERIFIÉE ; seul le libellé « médiane » est à préciser.
- Aire 0,948 % : VERIFIÉE.
- Aucun document n'a été modifié. Les corrections de libellé restent à décider.
