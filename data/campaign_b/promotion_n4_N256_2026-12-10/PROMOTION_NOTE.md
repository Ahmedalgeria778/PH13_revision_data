# Promotion n=4 N=256 (2026-12-10)

Audit independant sans --apply: accepted=true, R_u_max=9.921015818641207e-09. SHA-256 NPZ f76069a52850b0609964c2fb76f062a5965a6e1cd49ab2eec1350ec75afd4693 (avant=apres).

Promotion: --apply a execute la verification puis a echoue sur un bug local d'ecriture de la provenance dans verify_and_update.py (variable 'prov' ecrasee). Le result JSON etait deja ecrit; la provenance et le manifeste ont ete completes par un script dedie reproduisant exactement les champs de --apply, sans nouvelle simulation ni modification du NPZ.

Statut final: accepted (voir manifeste post-promotion).
