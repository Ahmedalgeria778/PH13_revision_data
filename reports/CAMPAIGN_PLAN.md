# Plan des campagnes ciblees -- resubmission PH13

Objectif : transformer une demonstration de sensibilite a la resolution en une
identification quantitative de l'origine de cette sensibilite et des conclusions
physiques robustes.

| Campagne interne | Question scientifique | Livrable principal | Rapporteurs |
|---|---|---|---|
| A (= campagne 1) | Variation entre resolutions : resolution, epaisseur parietale ou jonctions ? | `data/campaign_a/` | #1 MC3, #2 MR2-3, #4 NC2/5, #5 C2 |
| B (= campagne 2) | Les tendances N=128..512 survivent-elles a N=1024 ? | `data/campaign_b/` | #1, #2, #4, #5 |
| C (= campagne 3) | Le comportement subsiste-t-il sans discontinuite de vitesse aux jonctions ? | `data/campaign_c/` | #2 MR4, #4 NC2, #5 C2-3 |
| D (= campagnes 4 et 5) | Bilan energetique Couette et fiabilite des estimateurs de gradients | `data/campaign_d/` | #4 NC4, #2 MR3 |

## Ordre d'execution

1. A : terminee a partir des champs archives, sans nouvelle simulation.
2. B : quatre cas N=1024 relances en deux phases depuis les checkpoints :
   pre-relaxation a U=0.05 au meme Re, puis retour au scaling diffusive
   exact U=0.00625 pour la convergence finale.
3. C : neuf cas regularises, lances seulement apres B, avec la meme
   preconditioning a U=0.05 en conservant la forme du couvercle regularise.
4. D : validation Couette/rotation solide puis exploitation des champs B et C.

## Regles d'analyse

- Supports physiques fixes : delta/Lc dans {0.025, 0.05, 0.10}, r0 dans
  {0, 0.03125, 0.0625, 0.125, 0.25}, h_N = 2/(N-1).
- Schemas et jeux de grilles toujours etiquetes ; aucun melange silencieux.
- Comparaison 512 -> 1024 sur D_core et sur les differences geometriques
  appariees, pas seulement sur la dissipation totale.
- Pour C, I2 = int |u_w|^2 ds est rapporte avec chaque resultat ; la limite
  ell -> 0 n'est pas revendiquee comme finie.
- Pour D, l'estimateur MEM n'est utilise sur la cavite que si Couette donne
  P/D proche de 1 sur la grille fine et si l'estimateur MRT est valide sur
  Couette et rotation solide.
- Si le creu reste sous deux fois l'incertitude de resolution, la phrase
  prudente deja inseree dans le manuscrit est conservee telle quelle.
