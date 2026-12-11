# Promotion n=4 N=512 (2026-12-11)

Audit independant sans --apply: accepted=true, R_u_max=9.962460706150389e-09, R_u_last=8.920293034926552e-09. SHA-256 NPZ 2055e03020404d36c85b921f506822a06e14cc2899a24102aaecbe33eea1509f (avant=apres promotion).

Qualification: accepted, marginal threshold clearance (0.38% below 1e-8).

Promotion: verify_and_update.py --apply apres correction du bug local 'prov' ecrase dans le script temporaire. Le second passage a reproduit exactement les memes residus. Controle post-promotion: already_accepted avec le meme SHA-256.

Le NPZ n'a pas ete modifie par la promotion.
