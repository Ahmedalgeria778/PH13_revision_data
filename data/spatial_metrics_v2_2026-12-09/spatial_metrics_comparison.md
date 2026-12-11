# Comparaison de deux observables spatiales : $d_{core}$ et $d_{mask}$

Branche B (couvercle diffusif), $Re=1000$, géométries $n=2$ et $n=8$,
résolutions $N=256,512,728$. Aucun nouveau calcul LBM : les six champs NPZ sont
ouverts en lecture seule et leur SHA-256 est vérifié avant et après (identique,
voir `spatial_metrics_provenance.csv`). Le champ $n=4$, $N=728$ n'est ni lu ni
touché.

## 1. Définitions et supports

Soit $h=2/(N-1)$, $\varphi = S_{\rm lbm}{:}S_{\rm lbm}/Re$ avec
$S{:}S=2u_{x,x}^2+2u_{y,y}^2+(u_{x,y}+u_{y,x})^2$ et des gradients centrés.

| objet | définition |
|---|---|
| $F$ | cellules fluides du NPZ (`fluid`) |
| $M=M_{\rm valid}$ | masque gradient-valide à cinq points : nœud fluide dont les quatre voisins directs (haut, bas, gauche, droite) sont fluides (`gradient_valid_mask`) |
| $M_{r_0}$ | $M\cap\{|\mathbf x-(\pm1,0)|>r_0\}$ pour les deux jonctions |
| $M_0$ | $M_{r_0=0}=M$ : aucune exclusion de jonction. C'est une notation explicite, pas un masque différent |
| $M_{\delta,r_0}$ | $M_{r_0}\cap\{d(\mathbf x,\Gamma_n)>\delta\}$ |
| $A_{\rm mask}$ | ${\rm card}(M)\,h^2$ |
| $D_{\rm mask}$ | $2\sum_{M}\varphi\,h^2$ |
| $d_{\rm mask}$ | $D_{\rm mask}/A_{\rm mask}$ |
| $A_{\rm core}$ | ${\rm card}(M_{\delta,r_0})\,h^2$, $\delta=0.05\,L_c=0.1$, $r_0=0.0625$ |
| $d_{\rm core}$ | $D_{\rm core}/A_{\rm core}$ |

**Attention à un homonyme.** `05_dataset/verify_final_state.py` appelle
`mask` la bande proche paroi $M_{r_0}\cap\{d\le\delta\}$ ($r_0=0.0625$) et
retourne un `D_mask` qui est en fait $D_{\rm wall}$ sur ce support. Ce nom local
n'est **pas** le dénominateur $A_{\rm mask}$ du manuscrit (révision #4.3). Ici,
$d_{\rm mask}$ suit la convention du manuscrit et de
`scripts/core_wall/core_wall_budget.py` : dissipation sur le masque
gradient-valide complet $M$, divisée par $A_{\rm mask}={\rm card}(M)h^2$.
$D_{\rm total}$ ($r_0=0.0625$) n'est jamais substitué à $D_{\rm mask}$.

## 2. Valeurs aux trois résolutions

$A_{\rm mask}$ en unités $L_c^2$, $D$ et $d$ dans les unités de production
($h=2/(N-1)$, $L_c=2$). La dernière colonne est indicative : c'est
$D_{\rm total}/A_{\rm total}$ à $r_0=0.0625$, **pas** $d_{\rm mask}$.

| n | N | $A_{\rm mask}$ | $D_{\rm mask}$ | $d_{\rm mask}$ | $d_{\rm core}$ | $d_{\rm core}/d_{\rm mask}$ | $d_{\rm total}$ (indic.) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 256 | 3.095425 | 3.237509e-02 | 1.045901e-02 | 1.710323e-03 | 0.1635 | 9.482105e-03 |
| 2 | 512 | 3.118370 | 3.799342e-02 | 1.218374e-02 | 1.696200e-03 | 0.1392 | 1.034152e-02 |
| 2 | 728 | 3.125808 | 4.038583e-02 | 1.292013e-02 | 1.695876e-03 | 0.1313 | 1.059416e-02 |
| 8 | 256 | 3.838524 | 3.584730e-02 | 9.338825e-03 | 3.359328e-03 | 0.3597 | 8.591353e-03 |
| 8 | 512 | 3.877068 | 4.203208e-02 | 1.084120e-02 | 3.312290e-03 | 0.3055 | 9.455809e-03 |
| 8 | 728 | 3.888135 | 4.460924e-02 | 1.147317e-02 | 3.298914e-03 | 0.2875 | 9.726249e-03 |

## 3. Convergence (Richardson non uniforme)

Les rapports de raffinement sont ceux des pas réels
$h=2/(N-1)$ : $r_{12}=h_{256}/h_{512}=511/255=2.00392$,
$r_{23}=h_{512}/h_{728}=727/511=1.42270$.
$\Delta_{12}=|Q_{512}-Q_{256}|/|Q_{512}|$,
$\Delta_{23}=|Q_{728}-Q_{512}|/|Q_{728}|$ ; l'ordre apparent $p$ est la racine de
$|\Delta_{12}|/|\Delta_{23}|=(r_{12}^{p}-1)/(1-r_{23}^{-p})$ dans $[0.1,8]$, et
$GCI=1.25\,\Delta_{23}/(r_{23}^{p}-1)$.

| observable | n | $Q_{256}$ | $Q_{512}$ | $Q_{728}$ | $\Delta_{12}$ | $\Delta_{23}$ | p | $\varphi_{\rm ext}$ | GCI |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $d_{\rm core}$ | 2 | 1.710323e-03 | 1.696200e-03 | 1.695876e-03 | 8.3264e-03 | 1.9120e-04 | 5.219 | 1.695815e-03 | 4.5123e-05 |
| $d_{\rm mask}$ | 2 | 1.045901e-02 | 1.218374e-02 | 1.292013e-02 | 1.4156e-01 | 5.6995e-02 | 0.435 | 1.735863e-02 | 4.2942e-01 |
| $D_{\rm mask}$ | 2 | 3.237509e-02 | 3.799342e-02 | 4.038583e-02 | 1.4788e-01 | 5.9239e-02 | 0.445 | 5.447749e-02 | 4.3616e-01 |
| $A_{\rm mask}$ | 2 | 3.095425e+00 | 3.118370e+00 | 3.125808e+00 | 7.3582e-03 | 2.3793e-03 | 0.839 | 3.147406e+00 | 8.6372e-03 |
| $d_{\rm core}$ | 8 | 3.359328e-03 | 3.312290e-03 | 3.298914e-03 | 1.4201e-02 | 4.0547e-03 | 1.065 | 3.269552e-03 | 1.1126e-02 |
| $d_{\rm mask}$ | 8 | 9.338825e-03 | 1.084120e-02 | 1.147317e-02 | 1.3858e-01 | 5.5083e-02 | 0.459 | 1.506822e-02 | 3.9168e-01 |
| $D_{\rm mask}$ | 8 | 3.584730e-02 | 4.203208e-02 | 4.460924e-02 | 1.4714e-01 | 5.7772e-02 | 0.482 | 5.851713e-02 | 3.8971e-01 |
| $A_{\rm mask}$ | 8 | 3.838524e+00 | 3.877068e+00 | 3.888135e+00 | 9.9417e-03 | 2.8462e-03 | 1.060 | 3.912560e+00 | 7.8525e-03 |

Les valeurs de $d_{\rm total}$ indicatif (non montrées) donnent
$p=1.056$ (n=2) et $p=0.951$ (n=8), GCI $6.6\%$ et $8.7\%$.

## 4. Vérifications de cohérence

- **Seconde implémentation** (`np.gradient` au lieu des différences centrées
  explicites de `campaign_a_fixed_support.strain_density`) : écart relatif nul
  sur les six champs pour $D_{\rm mask}$ (égalité en double précision).
- **Métadonnées du solveur** (`_meta.last.dissipation`, `_meta.last.n_valid`) :
  $n_{\rm valid}$ égaux à ${\rm card}(M)$ et écart relatif sur $D_{\rm mask}$
  $\le 3.2\times10^{-11}$ pour les six champs.
- **Identités sur $M$** via `campaign_a_fixed_support.analyse_field` à
  $r_0=0$ : $D_{\rm mask}=D_{\rm base}$, $A_{\rm mask}=A_{\rm core}+A_{\rm wall}$,
  $|D_{\rm core}+D_{\rm wall}-D_{\rm base}|\le 10^{-16}$.
- **Valeur connue du manuscrit** : sur le champ de production
  `data_conv256/se_n2p0_Re1000_N256.npz` (n=2, N=256, Re=1000), la même
  fonction donne $d_{\rm mask}=0.010289481327252568$, contre
  $0.01028948132725264$ dans `data/core_wall/core_wall_budget.csv`
  (révision #4.3, $\delta=0.05$) : écart relatif $6.9\times10^{-15}$.
  C'est la même convention de support et de dénominateur, sur un autre champ.
- **SHA-256** des six NPZ : identiques avant et après l'analyse.

## 5. Sensibilité et interprétation prudente

- **$d_{\rm mask}$ est très peu convergé** : il varie de +23.5 % (n=2) et
  +22.8 % (n=8) entre $N=256$ et $N=728$, encore de +5.7 % et +5.5 % entre
  $N=512$ et $N=728$. L'ordre apparent est $p\approx0.44$-$0.46$ et le GCI
  $\approx39$-$43$ %. L'extrapolation de Richardson ($\varphi_{\rm ext}$) est
  loin des valeurs calculées et n'est pas fiable dans ce régime.
- **$d_{\rm core}$ est beaucoup plus stable** : variation totale de 0.84 %
  (n=2) et 1.83 % (n=8), avec $\Delta_{23}=0.019$ % (n=2) et 0.41 % (n=8).
  L'ordre $p\approx5.2$ pour n=2 est probablement une annulation d'erreurs
  plutôt qu'un ordre réel ; pour n=8, $p\approx1.06$ et le GCI vaut 1.1 %.
- **L'aire du masque n'explique pas la lenteur de $d_{\rm mask}$** :
  $A_{\rm mask}$ converge avec $p\approx0.84$-$1.06$ ($\Delta_{23}<0.3$ %).
  C'est $D_{\rm mask}$ ($p\approx0.44$-$0.48$) qui porte la sensibilité,
  c'est-à-dire le champ de dissipation intégré, pas le support.
- **$D_{\rm mask}$ est dominé par la paroi** : la fraction $D_{\rm wall}/D_{\rm mask}$
  (découpage au bord superelliptique exact, $M$, $\delta=0.1$) vaut 86.5, 88.6,
  89.3 % pour n=2 et 69.9, 74.8, 76.4 % pour n=8 à N=256/512/728.
  $D_{\rm mask}$ inclut en outre le voisinage des jonctions que $D_{\rm total}$
  exclut : $(D_{\rm mask}-D_{\rm total})/D_{\rm mask}$ vaut 9.6, 15.4, 18.3 %
  (n=2) et 8.2, 13.0, 15.5 % (n=8). Cette part croît avec $N$, ce qui est
  cohérent avec une contribution singulière proche paroi/jonction qui converge
  lentement.
- **Les deux observables ne donnent pas le même classement en n** :
  $d_{\rm core}(n=2)<d_{\rm core}(n=8)$ à toutes les résolutions, mais
  $d_{\rm mask}(n=2)>d_{\rm mask}(n=8)$ à toutes les résolutions. Ce n'est pas
  une contradiction : $d_{\rm core}$ est une moyenne sur le cœur profond,
  $d_{\rm mask}$ une moyenne sur tout le masque, dominée par la paroi. Les deux
  quantités ne doivent pas être mélangées ni présentées l'une comme une
  version « corrigée » de l'autre.
- **$d_{\rm total}$ indicatif n'est pas $d_{\rm mask}$** : il converge comme
  $D_{\rm total}$ ($p\approx0.95$-$1.06$, GCI 6.6-8.7 %) et sert seulement de
  repère.

En pratique, à $N=728$, $d_{\rm mask}$ ne doit pas être cité comme une valeur
convergée : le GCI de ~40 % en donne l'incertitude de discrétisation. $d_{\rm core}$
est raisonnablement convergé pour n=2 et modérément pour n=8.

## 6. Portée

Ces résultats portent sur $n=2$ et $n=8$ seulement, branche B diffusive,
$Re=1000$. Ils **ne démontrent pas** que le minimum global en $n$ est atteint :
le champ $n=4$, $N=728$ est encore en cours. Aucune conclusion sur l'optimum
en $n$ n'est tirée.
