# Campagne B — vérification post-hoc de convergence

> **CORRECTION (2026-12-06).** Ce rapport est conservé pour l'historique ; sa
> version originale est archivée avec son SHA-256
> `a9967c21a9081321710392e53749dfe95de1adc7bfe15469ed7b1a228ab5ebc9`
> (`reports/_archive_superseded_2026-12-06/`).
> Deux points sont périmés :
> 1. **Fenêtres** : ce rapport utilise des fenêtres de 50 itérations (3 fenêtres).
>    Le protocole accepté utilise des fenêtres de **100 pas**, 10 fenêtres
>    consécutives, `R_u < 1e-8` avec remise à zéro de la série en cas d'échec.
> 2. **`n=4`, Re=100, N=728** : le champ décrit ci-dessous comme rejeté a depuis
>    été remplacé ; le champ de remplacement est **accepté**
>    (`R_u` post-hoc = 9,761e-9).
> Bilan à jour : `reports/RESULTS_CONSOLIDATED_2026-12-06.md`.

Trois conditions cumulatives : (1) résidu normalisé
$R_u=||Delta u||_2/(U_lid sqrt(N_f))<10^-8$, (2) stabilité de
$E_k$, $D_core$, $D_mask$, $psi_max$ sur des fenêtres consécutives
(span relatif < 1e-3), (3) absence de dérive systématique de $D_core$ et
$D_mask$ (pente relative < 1e-3 par fenêtre).

Fenêtre : 50 itérations, 3 fenêtres. *(Périmé : protocole accepté = 100 pas, 10 fenêtres.)*

## se_n4p0_Re100_N728_diffusive — champ rejeté, conservé en `.rejected_20261128`

La valeur $R_u=7,45x10^-16$ initialement enregistrée dans le manifeste
était le **premier point de la phase finale** : la vitesse renvoyée au premier
pas est antérieure à la collision. Elle ne doit pas être lue comme une
convergence. Les valeurs corrigées ci-dessous proviennent de la vérification
indépendante sur fenêtres consécutives.

- $R_u$ maximal vérifié : 1.518929e-02 (dernière fenêtre 1.279210e-02)
- stabilité : $E_k$ 4.920e-03, $D_core$ 8.323e-02, $D_mask$ 1.870e-01, $psi_max$ 1.255e-02
- dérive : $D_core$ 2.741e-02, $D_mask$ 3.546e-02 par fenêtre
- **accepté** : non

Ce champ a été écarté ; le cas est relancé avec le critère corrigé
(≥ 10 000 itérations puis trois fenêtres de 100 pas à $R_u<10^-8$) et un budget
de 2 millions d'itérations. Le nouveau champ remplacera cette entrée lorsqu'il
sera écrit, avec son propre $R_u$ issu de la fin de l'historique.
