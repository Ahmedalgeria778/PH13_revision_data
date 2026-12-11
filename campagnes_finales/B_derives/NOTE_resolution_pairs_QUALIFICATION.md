# Note de qualification — `campaign_b_resolution_pairs.csv` (2026-12-06)

Ces 45 lignes comparent le champ B diffusif à N=728 avec des champs N=512
de l'archive. Elles ne constituent **pas** une convergence spatiale :

* les champs N=512 pris par `find_512_field` proviennent de dossiers au
  protocole de couvercle **tangentiel** (`data_convHR`, `data_corner`,
  `data_conv256`, etc., colonne `scheme_lo = production`) ;
* le champ N=728 est au protocole **diffusif** (`U_lid = 0,05·128/N`) ;
* les deux côtés ne partagent donc ni la loi de couvercle ni le schéma de
  vitesse ; les écarts mélangent résolution et protocole ;
* aucun de ces champs N=512 n'est certifié par le critère robuste.

Usage autorisé : diagnostic de l'ordre de grandeur de l'écart initial
(~15 %) dans l'annexe. Usage interdit : GCI, ordre apparent, ou toute
affirmation de convergence spatiale.

La seule comparaison spatiale certifiée à protocole identique est la paire
C `n=4`, N=256→512, ε=0,05 (voir `data/campaign_c_run_2026-12-06/`).
