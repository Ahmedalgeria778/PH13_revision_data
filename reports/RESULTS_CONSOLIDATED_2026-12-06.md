# PH13 — Résultats finaux consolidés (2026-12-06)

Statut : **qualification de sensibilité à la résolution**. Aucune de ces
données ne constitue une certification de convergence spatiale asymptotique.
Les branches B (couvercle diffusif) et C (couvercle régularisé) ne sont pas
fusionnées.

## 1. Branche B — couvercle diffusif, Re=1000

| Cas | Résolution | Statut | Preuve |
|---|---|---|---|
| n=2 | N=728 | accepté (ext1) | R_u,max = 6,149e-9 ; dU_max ≈ 1,3e-10 ; gate et promotion vérifiés le 2026-12-06 |
| n=8 | N=728 | accepté (ext1) | R_u,max = 6,836e-9 ; dU_max ≈ 1,8e-10 ; idem |
| n=2, n=8 originaux | N=728 | **non acceptés** (audit négatif, conservés) | R_u,max post-hoc 1,021e-8 et 1,056e-8 |
| n=4 | N=256 diffusif | **accepté, promu canoniquement (2026-12-10)** | audit indépendant : `R_u,max = 9,921e-9`, SHA `f76069…` |
| n=4 | N=512 diffusif (nouveau champ) | **accepté, promu canoniquement (2026-12-11)** | audit indépendant : `R_u,max = 9,962e-9` (marge 0,38 %), SHA `2055e0…` |
| n=4 | anciens finaux `data_diffusive` N=128, 384, 512 | **diagnostic seulement** | fichiers finaux sans `f` : aucun audit robuste possible |
| n=4 | N=512 | ancien checkpoint `ckpt_backup` (f, it=900 000) | audit de reprise terminé : non certifiable (voir § 4) |
| n=4 | N=728 | en calcul (phase finale) ; archive pre-cap invalide conservée séparément | — |
| n=4, Re=100 | N=728 | accepté (champ de remplacement) | R_u,post-hoc = 9,76e-9 |

Les originaux `n=2` et `n=8` ont D_core identique à l'arrondi près aux champs
ext1 : le statut de certification ne change pas les observables.

**Dissipation de cœur à N=728 (δ/L_c = 0,05, r0 = 0,0625)** : D_core(n=2) = 4,316e-3 ;
D_core(n=8) = 1,0545e-2. Variation depuis N=512 (protocole tangentiel, non comparable) :
−0,25 % et −0,65 %. **Cette variation ne doit pas être présentée comme une convergence.**

## 2. Branche C — couvercle régularisé, Re=1000

| Cas | N | ℓ/L_c | R_u,max | D total | D/A_base | Accepté |
|---|---|---|---|---|---|---|
| n=2 | 512 | 0,05 | 9,995e-9 | 0,035783 | 0,011475 | oui |
| n=4 | 256 | 0,05 | 9,981e-9 | 0,031448 | 0,008621 | oui |
| n=4 | 512 | 0,025 | 9,996e-9 | 0,036994 | 0,010059 | oui |
| n=4 | 512 | 0,05 | 9,995e-9 | 0,036440 | 0,009908 | oui |
| n=8 | 512 | 0,05 | 9,996e-9 | 0,041398 | 0,010678 | oui |

**Paire de sensibilité `n=4`, N=256→512, ℓ/L_c=0,05** (fichier canonique remplacé
le 2026-12-06 ; ancien CSV vide archivé avec SHA-256 `3c7576…`) :
- dissipation totale : +15,9 % ;
- dissipation de cœur : −0,9 % ;
- dissipation pariétale : environ +22 %.

**Interprétation** : la sensibilité à la résolution se situe dans la bande
pariétale. Cette sensibilité n'est pas une preuve de convergence ; elle borne
l'effet du raffinement sur la quantité pariétale dans cette branche.

**Dépendance en ℓ (n=4, N=512)** : D passe de 0,03644 (ℓ=0,05) à 0,03699 (ℓ=0,025).

**Ordre géométrique** : à N=512, D/A_base vérifie n=4 < n=8 et n=4 < n=2.
Seules trois géométries sont disponibles dans cette branche.

## 3. Minimum de D/A (position de n*)

- **Archive B, N=256, Re=1000, δ/L_c=0,05** (`core_wall_budget`, 253 cas) : parmi
  n ∈ {2, 3, 4, 6, 8}, D/A_mask est minimal en **n=4** (0,008797).
- **Branche C, N=512 et N=256** : parmi n ∈ {2, 4, 8}, D/A_base est minimal en
  **n=4** aux deux résolutions (0,010059 à ℓ=0,025 ; 0,009908 à ℓ=0,05 ; 0,008621 à N=256).

Conclusion prudente : n* = 4 est le minimiseur observé dans les données
disponibles, à deux résolutions dans la branche C et à une résolution dans la
branche B. **Le minimum n'est pas établi à N=728 dans la branche diffusive**,
faute de champ n=4 à cette résolution.

**Contribution cœur/paroi (archive, N=256)** : la hausse de D/A entre n=4 et n=8
est à 87,8 % cœur. Ce chiffre est la part de la hausse, non la part de D/A
(cœur = 30,7 % de D/A à n=8).

## 4. Audit du checkpoint `n=4`, N=512 (terminé le 2026-12-07 : NON certifiable)

- **Reprise exacte** : après 17 300 pas (900 000 → 917 300), ρ est identique bit à bit au champ final sur les 241 804 nœuds fluides, et `u` est fini. Le checkpoint est donc un état de reprise cohérent.
- **Audit canonique (10 fenêtres × 100 pas)** sur l'état rejoué : `R_u,max = 3,266e-6`, `R_u,last = 3,032e-6`, `accepted = 0` (`residual_ok = 0`). Observables stables, sans dérive.
- **Conclusion** : l’ancien état rejoué n’est pas convergé au seuil robuste ; son résidu est environ 300 fois au-dessus de 1e-8, sans enveloppe décroissante. Il ne mérite pas de prolongation et il n'y aura pas de récupération artificielle. Un champ N=512 neuf a donc été calculé : il a convergé selon le driver, passé l’audit indépendant (`R_u,max = 9,962e-9`, marge 0,38 %) et été promu canoniquement le 2026-12-11 (SHA-256 `2055e0…`).
- **Débit mesuré à N=512, n=4** : 1,87 it/s pendant la certification, contre 16 à 22 it/s pour n=2 et n=8. Un test contrôlé de 1 000 pas, sans autre charge, donne **17,4 it/s** pour n=4 et **20,8 it/s** pour n=2 : l'écart venait de l'exécution concurrente, pas de la géométrie. Un champ N=512 neuf (917 300 itérations au taux historique) coûterait donc environ 14,6 h.

## 4bis. Benchmarks de faisabilité (10 000 pas, phase finale, 2026-12-07)

| Config | Débit | 10 000 pas | R_u max → dernier | ρ min–max (fluide) |
|---|---:|---:|---:|---|
| n=2, N=256 | 91,1 it/s | 110 s | 6,55e-3 → 3,28e-3 | 0,99916–1,00149 |
| n=8, N=256 | 66,5 it/s | 150 s | 7,30e-3 → 2,88e-3 | 0,99918–1,00138 |
| n=2, N=512 | 22,3 it/s | 448 s | 9,22e-3 → 8,00e-4 | 0,99969–1,00057 |
| n=8, N=512 | 16,2 it/s | 617 s | 5,57e-3 → 1,17e-3 | 0,99960–1,00053 |

Ce ne sont pas des certifications temporelles : les résidus partent de ~1e-2 et décroissent ; les densités restent finies et proches de 1.

## 5. Éléments périmés à corriger (sans modifier les données)

- `CAMPAIGN_B_CONVERGENCE_VERIFICATION.md` : fenêtres de 50 pas (protocole
  accepté : 100 pas) ; le champ n=4 Re=100 décrit comme rejeté a depuis été
  remplacé et accepté.
- `FINAL_SCIENTIFIC_REVISION_REPORT.md` (25 nov.) : comptes et diagnostics
  valables ; ne reflète pas les promotions du 6 décembre.
- README `campaign_c_run_2026-12-06` : l'en-tête « 512 → 1024 » est un gabarit
  périmé ; les valeurs affichées sont celles de la paire 256→512.

## 6. Non concluant (à ne pas présenter comme résultat)

- Puissance du couvercle `P_lid` : non vérifiable à partir des champs finaux
  (aucun `f`) ; `P/Φ` ≠ 1 sur les calculs disponibles.
- Identité de bilan `∫div F/(−∫2φ)` : valeur −4,42 au lieu de +1.
- Anciens champs finaux `data_diffusive` n=4 Re=1000 (N=128–512) : diagnostic uniquement. Les nouveaux champs diffusifs N=256 et N=512 sont, eux, certifiés et promus.

## 8. Décomposition pariétale/cœur des triplets certifiés (2026-12-10)

À support physique fixe (`r0 = 0,0625`, `δ/Lc = 0,05`), les triplets certifiés
`n=2` et `n=8` donnent :

| n | N | D_wall | D_core | Part pariétale |
|---|---:|---:|---:|---:|
| 2 | 256 | 0,0249087 | 0,0043561 | 85,1 % |
| 2 | 512 | 0,0278209 | 0,0043169 | 86,6 % |
| 2 | 728 | 0,0286800 | 0,0043160 | 86,9 % |
| 8 | 256 | 0,0221277 | 0,0107722 | 67,3 % |
| 8 | 512 | 0,0259636 | 0,0105958 | 71,0 % |
| 8 | 728 | 0,0271629 | 0,0105446 | 72,0 % |

Entre N=256 et N=728, `D_wall` augmente de 15,14 % (`n=2`) et 22,76 % (`n=8`),
alors que `D_core` diminue de 0,92 % et 2,11 %. La sensibilité au raffinement
est donc principalement associée à la contribution pariétale sur ce support,
sans que cela établisse à lui seul un mécanisme causal complet.

Pour `n=4`, l’extraction préliminaire certifiée à N=256 est disponible
(part pariétale 70,39 % à δ/Lc = 0,05), et le nouveau champ N=512 est désormais
certifié et promu ; sa décomposition pariétale/cœur reste à extraire. Les
valeurs intermédiaires du driver pour N=728 ne sont **pas** des résultats
certifiés et ne doivent pas être utilisées dans cette comparaison. La même
extraction sera refaite après certification du champ N=728.

## 7. Reste à faire (ordre proposé)

Aucun calcul n'est lancé avant décision.

1. **Décision sur le checkpoint n=4 N=512** (après le test de reprise).
2. **Benchmark 10 000 pas** à N=256 et N=512, pour n=2 et n=8 (approuvé).
3. **Champs B diffusifs à calculer** :
   - n=2 : N=256, N=512 (2) ;
   - n=8 : N=256, N=512 (2) ;
   - n=4 : N=256 (1), N=728 (1), et N=512 seulement si le checkpoint est rejeté (1).
   Total : **5 ou 6 champs**.
4. **Facultatif, branche C** : n=2 et n=8 à N=256 (2 champs).
5. **Documentation** : corriger les éléments périmés du § 5.
