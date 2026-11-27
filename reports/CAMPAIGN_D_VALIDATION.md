# Campagne D, étape 1 -- validation analytique de l'estimateur de puissance

Avant toute application aux champs superelliptiques des campagnes B et C,
l'estimateur de puissance par échange de moment (MEM) et la reconstruction
des contraintes par moments non équilibrés MRT sont validés sur Couette plan
et rotation solide.

Deux corrections de convention ont été nécessaires et sont documentées ici :

- la source de paroi est introduite après collision dans le solveur MRT ;
  l'échange de moment effectif porte le facteur `(2 tau - 1) = 6 nu_lbm`,
  sans lequel `P/D` dépend de `N` (2,604 / 1,302 / 0,651 pour N = 128/256/512) ;
- pour ce MRT, `m_8^{neq} = -rho (tau/3)(du_x/dy + du_y/dx)`, donc la
  reconstruction doit utiliser `tau/3 = nu_lbm + 1/6` et non `nu_lbm` seul.

## Couette plan, Re = 100, U = 0,05

| N | erreur D | erreur P | P/D | max \|S_xy^MRT - S_xy^FD\| / (U/H) | convergence |
|---:|---:|---:|---:|---:|---|
| 128 | 2,5e-5 % | 2,2e-4 % | 1,0000025 | 1,7e-6 | oui (600 it) |
| 256 | 8,9e-5 % | 6,4e-4 % | 0,9999927 | 1,1e-5 | oui (2000 it) |
| 512 | 1,3e-4 % | 1,2e-3 % | 0,9999868 | 2,9e-5 | oui (2800 it) |

Le bilan global des moments est vérifié à `~1e-9` près ; l'erreur maximale du
profil de vitesse est inférieure à `1,3e-6`.

## Rotation solide

`max |S_xy^MRT| / (omega N) = 6,2e-4` dans le cœur, et l'écart MRT–différences
finies est `8,8e-3` en norme relative au cisaillement de référence, contre
`0,23` avant correction. La rotation solide est donc bien quasi sans cisaillement.

## Portée

Ces tests valident **les estimateurs** sur un problème analytique. Ils ne
démontrent pas une fermeture énergétique globale de la cavité superelliptique ;
celle-ci ne sera examinée qu'après exploitation des champs B et C, et seulement
si les critères de convergence des campagnes précédentes sont satisfaits.

Données : `data/campaign_d/couette_power_validation.csv`,
`data/campaign_d/solid_body_rotation_validation.csv`.
