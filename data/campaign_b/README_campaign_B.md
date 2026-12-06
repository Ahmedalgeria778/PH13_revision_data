# Campagne B -- raffinement selectif N=728

Question : les tendances identifiees sur N=128, 256, 512 se maintiennent-elles a N=728 ?

Les deux cas de geometrie a Re=1000 (n=2 et n=8) sont a N=728, donc a resolution unique et comparable ; la comparaison a Re=1000 est donc une comparaison a deux geometries, pas a trois. Le cas n=4, Re=1000 a ete archive avec le tag `protocol_invalid_pre_cap` (la pre-relaxation a atteint son plafond de 300000 pas avec pre_converged=False) : ce n'est pas un resultat physique negatif, c'est un calcul non conforme au protocole, et il n'entre dans aucun contraste. n=4 est conserve uniquement a Re=100 (N=728). La reference n=4 a N=1024 a ete tentee puis abandonnee pour un defaut de protocole de pre-relaxation (pre_converged impossible) ; elle est conservee uniquement comme provenance et n'entre dans aucun contraste. Les signes et les amplitudes sont compares a la serie appariee N=512.

## Supports fixes

| n | N | D_core high-res | D_core N=512 (source) | changement |
|---:|---:|---:|---|---:|
| 2 | 728 | 4.315997e-03 | 4.326650e-03 (production) | -0.25% |
| 2 | 512 | 4.326650e-03 | 4.326650e-03 (production) | -0.25% |
| 8 | 728 | 1.054456e-02 | 1.061320e-02 (production) | -0.65% |
| 8 | 512 | 1.061320e-02 | 1.061320e-02 (production) | -0.65% |

## Differences geometriques appariees (Re=1000, delta/Lc=0.05, r0=0.0625)

| paire | N_i | N_j | Delta high-res | signe N=512 | signe high-res |
|---|---:|---:|---:|---|---|
| 2-8 | 728 | 728 | -6.228563e-03 | - | - |

Signes stables : 15/15 combinaisons support/paire.

## Interpretations autorisees

- Si les signes restent stables mais les amplitudes bougent, l'ordre geometrique est robuste et les ecarts quantitatifs restent sensibles a la resolution.
- Le minimum n'est considere comme identifiable que si son ecart au second depasse deux fois la variation de resolution appariee.
- Aucune convergence de la dissipation totale sur domaine complet n'est revendiquee ici.

## Fichiers

- `campaign_b_dissipation.csv`
- `campaign_b_resolution_pairs.csv`
- `campaign_b_geometry_pairs.csv`
- `campaign_b_minimum_stability.csv`
- `campaign_b_annuli.csv`

Les figures et leurs textes alternatifs sont dans `figures/campaign_b/`.
