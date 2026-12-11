# Triplets spatiaux n = 2 et n = 8 -- branche B diffusive, Re = 1000

Étude de convergence spatiale sur six champs LBM **déjà archivés** (aucun nouveau
calcul de champ), branche B à couvercle diffusif, $Re=1000$, géométries $n=2$ et
$n=8$, résolutions $N=256,512,728$. Le champ $n=4$, $N=728$ est **encore en
cours** et n'a été ni lu ni touché.

## 1. Données et provenance

| géométrie | N | NPZ (relatif à `05_dataset/`) | SHA-256 (avant = après) | $R_{u,\max}$ audit |
|---|---:|---|---|---:|
| n=2 | 256 | `data_diffusive_N256/se_n2p0_Re1000_N256_diffusive.npz` | `411002759e7c6357d3f885da73bfe078212b569b4348a426062a3fb4030c8ff1` | 9.935e-9 |
| n=8 | 256 | `data_diffusive_N256/se_n8p0_Re1000_N256_diffusive.npz` | `51d29fc9f0d68fd292d4b73bec8d5c1b119ecae865dcc159c97275367d0f5426` | 9.825e-9 |
| n=2 | 512 | `data_diffusive_N512/se_n2p0_Re1000_N512_diffusive.npz` | `c867c70fdde12429bfd3419ea7afae1da33e3369f816a1e90361b61bc2cfd9ce` | 9.911e-9 |
| n=8 | 512 | `data_diffusive_N512/se_n8p0_Re1000_N512_diffusive.npz` | `27680f11fa04be57d8fd457095b4ee4f473171f581d0f7a93734bcebb3d484f7` | 9.874e-9 |
| n=2 | 728 | `data_diffusive_N728/se_n2p0_Re1000_N728_diffusive_ext1.npz` | `1b344b3da712957c265a6b8664a7a689e046d29083cdd240391e66d35581c573` | 6.149e-9 |
| n=8 | 728 | `data_diffusive_N728/se_n8p0_Re1000_N728_diffusive_ext1.npz` | `b270a1e8cd5dd610df9fec7833d77970f7b3c2b98f8104c2550edf199ea82635` | 6.836e-9 |

Les six fichiers ont été ouverts en lecture seule. Leur SHA-256 a été recalculé
**après** l'analyse : il est identique à celui d'avant pour les six fichiers
(colonne `sha256_unchanged = 1` dans `provenance_triplets.csv`). Aucun NPZ,
aucun manifeste n'a été modifié. Le $R_{u,\max}$ est celui de l'audit de
certification fourni (maximum des fenêtres robustes, $<10^{-8}$ pour les six
champs) ; il est cohérent avec `residual_ru_lbm` stocké dans les NPZ.

## 2. Définitions (outils de révision réutilisés)

Les définitions sont celles déjà publiées, importées directement de
`scripts/final_revision/campaign_a_fixed_support.py` (`strain_density`,
`outside_junction_disks`, `analyse_field`, `boundary_tree`,
`gradient_valid_mask`) :

- $h_N=2/(N-1)$ ; $L_c=2$ ; jonctions en $(\pm1,0)$.
- $M_{\rm valid}$ : nœuds fluides dont les quatre voisins sont fluides
  (masque à cinq points, gradient centré valide).
- $M_{r_0}=M_{\rm valid}\cap\{|\mathbf x-(\pm1,0)|>r_0\}$.
- $M_{\delta,r_0}=M_{r_0}\cap\{d(\mathbf x,\Gamma_n)>\delta\}$, où $d$ est la
  distance euclidienne au bord superelliptique exact (120 000 points,
  `arc_uniform=True`, KD-tree en coordonnées physiques).
- $D=2\sum_M (S_{\rm lbm}{:}S_{\rm lbm}/Re)\,h_N^2$, avec
  $S{:}S=2u_{x,x}^2+2u_{y,y}^2+(u_{x,y}+u_{y,x})^2$ et des gradients centrés.
  C'est la convention « échelle de production » de `campaign_a_fixed_support`,
  identique pour tous les champs et toutes les résolutions.
- $D_{\rm total}=D_{\rm base}(r_0)$ sur le masque complet $M_{r_0}$ ;
  $D_{\rm wall}$ sur $M_{r_0}\setminus M_{\delta,r_0}$ ;
  $D_{\rm core}$ sur $M_{\delta,r_0}$. Par construction
  $D_{\rm core}+D_{\rm wall}=D_{\rm total}$ (résidu d'additivité nul à la
  précision machine).
- $A_{\rm core}={\rm card}(M_{\delta,r_0})\,h_N^2$ (aire équivalente du support
  cœur) et $d_{\rm core}=D_{\rm core}/A_{\rm core}$ (moyenne de densité de
  dissipation sur le support cœur). La grandeur anciennement notée « D/A »
  dans la première version de ce dossier est renommée $d_{\rm core}$ ici : il
  s'agissait bien de $D_{\rm core}/A_{\rm core}$ sur $M_{\delta,r_0}$, et non
  d'un rapport $D/A$ générique. La version d'origine est conservée telle
  quelle dans `_archive_v1_D_A_ambigu/` (avec `SHA256SUMS.txt`).
- $E_k=\tfrac12\sum_{\rm fluide}(u_x^2+u_y^2)h_N^2$ et
  $\psi_{\max}=\max_{\rm fluide}|\psi|$ avec $\psi$ intégré rangée par rangée
  ($\psi_{i,j}=\sum_{j'}(-u_y\,h)$), exactement les formules de
  `verify_final_state.observables` / `psi_max`, appliquées à la vitesse
  normalisée archivée, **sans avancer le solveur**.

Chaque résolution possède son propre $U_{\rm lid}$ et $\nu_{\rm lbm}$ avec
$U_{\rm lid}L_{\rm char}/\nu_{\rm lbm}=Re=1000$ ($L_{\rm char}=N-1$) : la
convention d'échelle Mach ($M/M_0=U/U_0=L_0/L$) est donc celle du jeu de données
d'origine, et aucune observable n'est renormalisée en fonction de $N$.

Support focal des tableaux : $\delta/L_c=0.05$ ($\delta=0.1$) et $r_0=0.0625$.
Le tableau complet $\delta/L_c\in\{0.025,0.05,0.10\}\times r_0\in\{0,0.03125,0.0625,0.125,0.25\}$
est conservé dans `table1_values.csv` (90 lignes).

## 3. Convergence

Pour chaque observable $Q$ et chaque géométrie :
$\Delta_{12}=|Q_{512}-Q_{256}|/|Q_{512}|$,
$\Delta_{23}=|Q_{728}-Q_{512}|/|Q_{728}|$,
$r_{12}=511/255$, $r_{23}=727/511$. L'ordre apparent $p$ est la racine de

$$|\Delta_{12}|/|\Delta_{23}|=(r_{12}^{p}-1)/(1-r_{23}^{-p})$$

obtenue par `scipy.optimize.brentq` sur $[0.1,8]$ ; $p$ n'est rapporté que si
une racine existe dans cet intervalle. L'extrapolation de Richardson
$\varphi_{\rm ext}=\varphi_3+(\varphi_3-\varphi_2)/(r_{23}^{p}-1)$ n'est donnée
que si la suite est monotone et $p$ existe. Le GCI
$=1.25\,|\Delta Q_{23}|/|\varphi_3|/(r_{23}^{p}-1)=1.25\,\Delta_{23}/(r_{23}^{p}-1)$
n'est donné que si la suite est monotone et $0.3\le p\le 6$ ; sinon la raison
du refus est écrite.

## 4. Résultats clés

### Tableau 1 (support focal)

| n | N | D_total | D_wall | D_core | A_core | d_core | E_k | psi_max |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 256 | 2.9265e-02 | 2.4909e-02 | 4.3561e-03 | 2.54696 | 1.7103e-03 | 3.6924e-01 | 3.4388e-01 |
| 2 | 512 | 3.2138e-02 | 2.7821e-02 | 4.3169e-03 | 2.54503 | 1.6962e-03 | 3.6879e-01 | 3.4417e-01 |
| 2 | 728 | 3.2996e-02 | 2.8680e-02 | 4.3160e-03 | 2.54500 | 1.6959e-03 | 3.6889e-01 | 3.4447e-01 |
| 8 | 256 | 3.2900e-02 | 2.2128e-02 | 1.0772e-02 | 3.20664 | 3.3593e-03 | 4.2206e-01 | 3.6276e-01 |
| 8 | 512 | 3.6559e-02 | 2.5964e-02 | 1.0596e-02 | 3.19893 | 3.3123e-03 | 4.2330e-01 | 3.6323e-01 |
| 8 | 728 | 3.7707e-02 | 2.7163e-02 | 1.0545e-02 | 3.19637 | 3.2989e-03 | 4.2372e-01 | 3.6337e-01 |

### Tableau 2 (convergence)

| n | observable | $\Delta_{12}$ | $\Delta_{23}$ | p | GCI | statut |
|---:|---|---:|---:|---:|---:|---|
| 2 | D_total | 8.94e-02 | 2.60e-02 | 1.031 | 7.42e-02 | justifié |
| 2 | D_wall | 1.047e-01 | 2.995e-02 | 1.061 | 8.26e-02 | justifié |
| 2 | D_core | 9.09e-03 | 2.04e-04 | 5.258 | 4.73e-05 | justifié |
| 2 | d_core | 8.33e-03 | 1.91e-04 | 5.219 | 4.51e-05 | justifié |
| 2 | E_k | 1.23e-03 | 2.77e-04 | (1.491) | -- | non justifié : suite non monotone |
| 2 | psi_max | 8.51e-04 | 8.64e-04 | -- | -- | non justifié : aucune racine p dans [0.1,8] |
| 8 | D_total | 1.001e-01 | 3.045e-02 | 0.951 | 9.56e-02 | justifié |
| 8 | D_wall | 1.477e-01 | 4.415e-02 | 0.983 | 1.333e-01 | justifié |
| 8 | D_core | 1.665e-02 | 4.858e-03 | 1.025 | 1.395e-02 | justifié |
| 8 | d_core | 1.420e-02 | 4.055e-03 | 1.065 | 1.113e-02 | justifié |
| 8 | E_k | 2.94e-03 | 9.80e-04 | 0.782 | 3.86e-03 | justifié |
| 8 | psi_max | 1.28e-03 | 3.85e-04 | 0.970 | 1.18e-03 | justifié |

Les valeurs complètes (Q256/Q512/Q728, $\varphi_{\rm ext}$) sont dans
`table2_convergence.csv` et `table2_convergence.md`.

## 5. Interprétation prudente

- **D_total et D_wall** (intégrales dominées par la paroi) convergent lentement :
  $p\approx0.95$-$1.06$, GCI de 7 % à 13 %. À $N=728$ ces quantités ne sont
  **pas** dans le régime asymptotique ; les extrapolations correspondantes sont
  indicatives et ne doivent pas être présentées comme des valeurs exactes.
- **D_core et d_core pour n=2** sont pratiquement stabilisés entre 512 et 728
  ($\Delta_{23}\approx2\times10^{-4}$, soit 0,02 %) ; l'ordre apparent
  $p\approx5.2$ est probablement une annulation d'erreurs plutôt qu'un ordre
  réel, et le GCI ($\approx4.5\times10^{-5}$) reste petit. On peut dire que ces
  deux quantités sont convergées à la précision du pas le plus fin, sans
  surinterpréter $p$.
- **D_core et d_core pour n=8** varient encore de 0,4-0,5 % entre 512 et 728
  ($p\approx1.0$, GCI $\approx1.1$-$1.4\times10^{-2}$) : moins convergées que
  pour n=2.
- **E_k** varie de moins de 0,3 %; pour n=8 $p=0.78$ et GCI $3.9\times10^{-3}$.
  Pour n=2 la suite n'est pas monotone, donc aucun GCI n'est justifié.
- **psi_max** est l'observable la moins robuste : pour n=8 $p=0.97$ et GCI
  $1.2\times10^{-3}$, mais pour n=2 aucune racine positive n'existe et
  $|\Delta_{23}|\approx|\Delta_{12}|$ : la différence ne décroît pas, donc
  psi_max n'est pas convergence pour n=2.
- À toutes les résolutions de cette branche, $d_{\rm core}(n=2)<d_{\rm core}(n=8)$
  ($1.696\times10^{-3}$ contre $3.299\times10^{-3}$ à $N=728$). Cela ne dit rien
  du minimum en $n$ : il manque $n=4$.
- Le support est défini dans les mêmes coordonnées physiques pour les trois
  résolutions, mais son aire discrétisée dérive légèrement avec $N$
  ($A_{\rm total}$ à $r_0=0.0625$ : n=2 de 3.0863 à 3.1145 ; n=8 de 3.8294 à
  3.8769, soit < 1 %). Cette dérive fait partie de l'erreur de discrétisation
  et n'est pas corrigée.

## 6. Portée

Ces résultats démontrent la **convergence spatiale pour n=2 et n=8
seulement** (branche B diffusive, $Re=1000$). Ils **ne démontrent pas** la
convergence du minimum global de $d_{\rm core}$ en fonction de $n$ : le champ
$n=4$, $N=728$ est encore en cours et n'entre pas dans cette étude. Aucune
conclusion sur l'optimum en $n$ ni sur $n=4$ n'est tirée ici.

## 7. Fichiers

- `table1_values.csv` / `table1_values.md` : tableau 1 (CSV complet 90 lignes).
- `table2_convergence.csv` / `table2_convergence.md` : tableau 2.
- `fig1_D_total_vs_N.png`, `fig2_D_wall_D_core_vs_N.png`,
  `fig3_d_core_vs_N.png` : figures 300 dpi, noir et blanc, marqueurs
  distincts (n=2 : cercle, n=8 : carré).
- `provenance_triplets.csv` : une ligne par résultat (géométrie, N, chemin
  NPZ, SHA-256 avant/après, $R_{u,\max}$ audit, support $\delta/r_0$,
  observable, valeur, définition).
- `analyse_triplets.py` : script reproductible
  (`py -3 analyse_triplets.py` depuis ce dossier).
