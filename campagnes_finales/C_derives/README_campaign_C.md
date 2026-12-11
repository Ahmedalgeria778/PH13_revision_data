# Campagne C -- couvercle regularise

Question : la dissipation et les tendances geometriques subsistent-elles quand la discontinuite de vitesse aux jonctions est supprimee ?

## Convergence 512 -> 1024, ell/Lc=0.05

| n | D_512 | D_1024 | changement |
|---:|---:|---:|---:|

## Dependance en ell (n=4, Re=1000)

| ell/Lc | I2/U^2 | D_512 | D_1024 |
|---:|---:|---:|---:|
| 0.025 | 3.448026 | 3.699354e-02 | nan |
| 0.05 | 3.387204 | 3.643967e-02 | nan |

## Signes geometriques

- N=512, 2-4 : Delta=-6.570114e-04, signe -.
- N=512, 4-8 : Delta=-4.958380e-03, signe -.
- N=512, 2-8 : Delta=-5.615391e-03, signe -.

## Regle d'interpretation

- La convergence est evaluee pour chaque ell fixe ; aucune limite ell -> 0 finie n'est revendiquee.
- Si le creu n'excede pas deux fois la variation 512 -> 1024, la conclusion prudente du manuscrit est conservee.
- I2 doit toujours etre rapporte : les minimums sont des proprietes de la paire geometrie-forcage.
