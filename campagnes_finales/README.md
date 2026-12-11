# Campagnes finales PH13 (état au 2026-12-07)

Dossier d'organisation unique : livrables **textuels** de toutes les campagnes,
dédupliqués par SHA-256 (voir `INDEX.csv` : 69 fichiers uniques copiés,
19 doublons ignorés, chacun pointé vers sa source canonique).

Les **NPZ ne sont pas copiés** : ils restent les sources canoniques, référencées
par leurs manifestes, dans `05_dataset/`. Les dupliquer créerait un risque de
divergence.

## Fait et finalisé

| Campagne | Résultat | Preuve |
|---|---|---|
| B ext1 `n=2` Re=1000 N=728 | accepté et promu, `R_u,max = 6,149e-9` | gate `accepted/protocol_ok/pre_converged/integrity_ok`, SHA `1b344b…` |
| B ext1 `n=8` Re=1000 N=728 | accepté et promu, `R_u,max = 6,836e-9` | idem, SHA `b270a1…` |
| B originaux `n=2`/`n=8` N=728 | **non acceptés**, conservés intacts | audit négatif 1,02e-8 / 1,06e-8 |
| B `n=4`, Re=100 N=728 | accepté | `R_u` post-hoc 9,76e-9 |
| B `n=4`, Re=1000, N=256 diffusif | **accepté, promu canoniquement (2026-12-10)** | audit indépendant `R_u,max = 9,921e-9`, SHA `f76069…`, post-promotion `already_accepted` |
| B `n=4`, Re=1000, N=512 diffusif (nouveau champ) | **accepté, promu canoniquement (2026-12-11)** | audit indépendant `R_u,max = 9,962e-9` (marge 0,38 %), SHA `2055e0…`, post-promotion `already_accepted` |
| B `n=4` Re=1000 N=512 (ancien checkpoint) | reprise exacte mais **non certifiable** | `R_u,max = 3,27e-6` > 1e-8 |
| B `n=4` Re=1000 anciens finaux `data_diffusive` | **diagnostic seulement** (pas de `f`) | audit impossible |
| B `n=4` Re=1000 N=728 | en calcul (nouveau champ) ; archive pre-cap invalide conservée | — |
| C reglid, 5 champs | acceptés | manifeste C, `R_u,max ≤ 9,997e-9` |
| C `n=4` N=256→512, ℓ/Lc=0,05 | paire analysée (sensibilité, pas convergence) | D total +15,9 %, cœur −0,9 %, paroi ~+22 % |
| FEM `n=8` nrefs=4–7 | self-convergence | p=4,26, GCI 0,031 %, E_grad 7,756 %, ε_D 1,208 % |
| Benchmarks N=256/512 (`n=2`,`n=8`) | 91/66/22/16 it/s | `n=4` N=512 contrôlé à 17,4 it/s |

Conclusion : les triplets `n=2` et `n=8` (256→512→728) existent et sont
certifiés. Pour `n=4`, N=256 et le nouveau N=512 sont certifiés/promus ;
il reste le N=728 pour compléter son triplet.

## Reste à faire

| Priorité | Action |
|---|---|
| 1 | Terminer, auditer et promouvoir `n=4` N=728 |
| 2 | Extraire la décomposition pariétale/cœur de `n=4` N=512, puis compléter après certification du N=728 |
| 3 | Comparer `n=2,4,8` à N=728 et examiner les exposants voisins de `n=4` avec des protocoles comparables |
| 4 | Auditer chaque nouveau champ (10 fenêtres × 100 pas, même protocole robuste) |
| 5 | Étudier la robustesse de `n*` sur plusieurs exposants à résolutions comparables |
| 6 | Réconcilier `D_mask` avec `M`/`M0` |
| 7 | Intégrer les nouveaux résultats au supplément et à la matrice de provenance |

## Sources inspectées (dont doublons)

- `05_dataset/` (canonique : `data_diffusive_N728`, `data_diffusive`, `data_regularized_lid`,
  `data_convHR`, `data_conv256`, `data_conv`, `data_corner`) ;
- `corrections for reviewer/PH13_revision_data/` (dérivés, rapports, promotion) ;
- `08_operator_results/PH13_manuscript/` (provenance, supplément) ;
- copies `C:/Users/user/Documents/travail pc taki*`, `Nouveau dossier/documentss/...` :
  mêmes noms de fichiers, versions antérieures, non utilisées ;
- `C:/Users/user/Documents/Qoder/...` : autre projet (audit de branches), hors périmètre ;
- projets `superellipse_ondulation_*` : autre géométrie (fond ondulé/aspect ratio), non comparables ;
- sessions OpenCode : aucun champ supplémentaire exploitable.
