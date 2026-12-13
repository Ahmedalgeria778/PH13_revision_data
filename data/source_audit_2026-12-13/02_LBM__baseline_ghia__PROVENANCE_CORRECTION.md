# Correction de provenance — ligne Ghia Re=1000 (Table S5 / Fig S9)

**Date :** 2026-11-12
**Statut :** corrigé dans le manuscrit révisé ; les artefacts originaux de ce
dossier ne sont **pas** modifiés (référence déclarée immuable).

## Ce qui est corrigé

- Table S5, ligne Re=1000 : `L2(u)` 1.41e-2 → **9.60e-3**, `Linf(u)` 3.00e-2 →
  **2.95e-2**, `L2(v)` 1.32e-2 → **1.40e-2**, `Linf(v)` 2.12e-2 → **2.81e-2**.
  Itérations 794 000 et résidu 9.64e-10 inchangés (identité du champ convergé).
- Fig S9, panneau droit : in-panel 0.0141 → **0.0096** (figure déjà régénérée le
  13 sept depuis le champ convergé ; sha256 identique à `fig1_ghia_validation.png`).
- Nouveau CSV machine-readable : **`ghia_validation_final_corrected.csv`** (ce
  dossier), régénérable par `06_physics/ecrire_ghia_validation_corrigee.py`.
  Colonnes : `Re,L2_u,Linf_u,L2_v,Linf_v,iters,residual,mean_count,field`.
- Le supplément révisé (Sec. S9.3) pointe ce CSV, déclare la provenance de
  l'ancienne ligne et l'invariance de la GCI. La ligne Re=100 est inchangée.

## Ce qui n'est PAS modifié (trace historique)

`ghia_validation_final.csv` (6 sept 16:54), `ghia_re1000_final.csv`,
`provenance.json` (18 sept), `lbm_summary.csv`, `validation_ghia_gci.csv`,
`fig1_ghia_validation.png`, `fig2_grid_convergence.png`, les npz et les logs.
Ces fichiers restent la trace de la campagne antérieure ; le CSV corrigé les
supplante sans les écraser.

## Chaîne de provenance (reconstituée)

1. **Campagne nominale POF1** : `MAX_ITER=200000`. Re=1000 uniform plafonné à
   200 000 it, résidu `4.735101441836336855e-06` (> tol 1e-9). Champ = moyenne
   temporelle sur it=100001..200000 (`settle_at=100000`).
2. **6 sept 16:54** : `ghia_validation_final.csv` écrit depuis ces champs
   nominaux → `L2(u)=1.4107802652681743e-2`.
3. **6 sept 16:07–16:57** : `resume_ghia_re1000.py` (max_iter=1e6) converge à
   794 000 it, résidu `9.637228532560770944e-10` → `ghia_re1000_final.csv`
   `L2(u)=9.600567763379187e-3`. Le bloc de consolidation de ce script n'a pas
   été exécuté dans ce run (script édité 16:51 en cours de run ; mtime du CSV
   16:54 < 16:57) → `ghia_validation_final.csv` n'a pas été mis à jour.
4. **13 sept** : `resume_pof1_converged.py` (cap 5e6 ⇒ `settle_at=2.5e6` ⇒
   `mean_count=0`) réécrit les npz Re500 (11:30, iters 374 000) et Re1000
   (15:45, iters 794 000) en champs **instantanés** convergés. Écart
   9.6006e-3 (moyenné) vs 9.5993e-3 (instantané) = 0.013 %.
5. **13 sept 18:05–18:07** : figures régénérées depuis les npz convergés
   (fig1 in-panel 0.0096) ; mais `lbm_analysis.py` l.67-72 laisse
   `ghia_validation_final.csv` (périmé) gagner → `validation_ghia_gci.csv`
   conserve 1.41e-2.
6. **18 sept** : `provenance.json` fige 1.41e-2 apparié à l'identité
   794 000 / 9.637e-10 → incohérence interne de la référence.
7. **Re=100** : npz intact depuis 6 sept 13:02, `mean_count=48000` (moyenné,
   convergé 148 000) → sa ligne se reproduit à 0.000e+00 sur les 4 métriques.

## Pourquoi Re=400 / Re=500 ne changent rien

- Table S5 ne comporte que **deux** lignes (100, 1000). Aucune ligne 400/500.
- **Re=400** : aucune ligne de base Ghia ; n'intervient que dans la
  cross-validation FEM (Table S7), solveur indépendant convergé.
- **Re=500 uniform** : plafonné nominalement (`cap reached`) puis relancé
  convergé (npz iters=374 000, `mean_count=0`) ; ses eps/K/Z ne sont cités
  nulle part dans les deux tex compilés.
- **Re=500 sin_2pi (GCI)** : N=128 convergé avant le cap (132 000) ; N=256/512
  plafonnés puis relancés convergés (246 000 / 462 000). `gci_progress.csv`
  (post-relance) → p=0.9196, eps*=1.159257e-2, **GCI=7.1446 %**, identique au
  in-panel de Fig S10 (7.14 %, 0.92, 1.1593e-2). Avant relance : p=1.0802,
  GCI=5.1626 % (non publié). La GCI publiée est donc **déjà convergée** et
  inchangée par la correction Ghia.

## Vérifications (scripts rejouables)

- `06_physics/ecrire_ghia_validation_corrigee.py` : régénère le CSV corrigé +
  porte tab:S5 (0 écart).
- `06_physics/verifier_metriques_ghia.py` : rejoue le protocole publié sur les
  npz → 0.000e+00 sur les 8 métriques vs CSV corrigé ; porte prose S9.3 12/12.
- `06_physics/auditer_re400_re500_gci.py` : audit Re400/500/GCI →
  `06_physics/results_provenance_re1000/audit_re400_re500_gci.md`.
- `06_physics/verifier_tables_ghia.py` : tables Ghia 1982 collationnées,
  0 divergence / 544 comparaisons.
- `06_physics/reproduire_ghia_re1000_nominal.py` : reproduction du run nominal
  200 000 it → `06_physics/results_provenance_re1000/` (verdict bit-exact
  consigné à la clôture du run, section ci-dessous).

## Reproduction nominale (bit-exact) — CLOS le 2026-11-12

Run reproduit : `06_physics/reproduire_ghia_re1000_nominal.py --iters 200000
--threads 1` (N=256, lid uniforme, tol=1e-9), journal
`06_physics/results_provenance_re1000/convergence_reproduit_Re1000_it200000.log`.

- **100 / 100 résidus égaux au bit** vs le journal nominal
  `docs/import_priorpaper_ghia/logs/convergence_Re1000_uniform.log` ;
  résidu final reproduit = `4.7351014418363369e-06` = nominal.
- `mean_count` reproduit = 100 000 (moyenne sur it=100001..200000), conforme au
  protocole `settle_at = max_iter//2`.
- Les 4 métriques du run reproduit égalent la ligne publiée à **0.0000 %** :
  `L2_u=1.4107802652681743e-2`, `Linf_u=3.0031910075291823e-2`,
  `L2_v=1.3211690584550372e-2`, `Linf_v=2.1247678507250123e-2`.
- **Verdict : la ligne publiée Re=1000 EST le run nominal plafonné à 200 000
  itérations**, et non le champ convergé archivé (écart archive/publié :
  −31.96 % sur L2_u, +32.35 % sur Linf_v).
- Signature point par point : l'écart nominal−archivé est concentré dans la
  couche de couvercle (y ≥ 0.95 : erreurs nominales −1.5e-2…−2.4e-2 contre
  −5.8e-3…−1.8e-2 pour le champ convergé) ; somme des carrés nominal 3.3835e-3
  vs archivé 1.5665e-3 (rapport 2.16). Cohérent avec un arrêt avant convergence
  de la couche de paroi mobile, pas avec une erreur de protocole.

Détail complet : `06_physics/results_provenance_re1000/provenance_re1000.md`
et `metriques_provenance_re1000.csv`.

## Portée / limites

- La correction ne touche ni la Réserve B, ni la Réserve C, ni `A_valid`, ni
  aucun chiffre du corps du manuscrit.
- Le biais de convention `L_char=N` vs `N-1` de la ligne de base
  (−0.391 % sur Re_eff) reste immatériel (+0.22…+0.33 % sur L2(u)), cf. A7.
- `tol=1e-9` ici vs `1e-8` pour la Réserve C : deux validations distinctes.