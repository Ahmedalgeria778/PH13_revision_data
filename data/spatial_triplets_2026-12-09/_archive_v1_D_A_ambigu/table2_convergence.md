# Tableau 2 -- convergence spatiale

$\Delta_{12}=|Q_{512}-Q_{256}|/|Q_{512}|$, $\Delta_{23}=|Q_{728}-Q_{512}|/|Q_{728}|$, $r_{12}=511/255$, $r_{23}=727/511$. Ordre apparent $p$ : racine de $|\Delta_{12}|/|\Delta_{23}|=(r_{12}^p-1)/(1-r_{23}^{-p})$ dans $[0.1,8]$. $\varphi_{ext}=\varphi_3+(\varphi_3-\varphi_2)/(r_{23}^p-1)$ (seulement si la suite est monotone et $p$ existe), $GCI=1.25\,|\Delta Q_{23}|/|\varphi_3|/(r_{23}^p-1)=1.25\,\Delta_{23}/(r_{23}^p-1)$ seulement si la suite est monotone et $0.3\le p\le 6$.

## Geometrie n = 2

| observable | Q256 | Q512 | Q728 | Delta12 | Delta23 | p | phi_ext | GCI | statut |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| D_total | 2.92648e-02 | 3.21378e-02 | 3.29960e-02 | 8.940e-02 | 2.601e-02 | 1.031 | 3.49542e-02 | 7.4185e-02 | GCI justifié |
| D_wall | 2.49087e-02 | 2.78209e-02 | 2.86800e-02 | 1.047e-01 | 2.995e-02 | 1.061 | 3.05743e-02 | 8.2563e-02 | GCI justifié |
| D_core | 4.35612e-03 | 4.31687e-03 | 4.31600e-03 | 9.092e-03 | 2.035e-04 | 5.258 | 4.31583e-03 | 4.7250e-05 | GCI justifié |
| D_over_A | 1.71032e-03 | 1.69620e-03 | 1.69588e-03 | 8.326e-03 | 1.912e-04 | 5.219 | 1.69581e-03 | 4.5123e-05 | GCI justifié |
| E_k | 3.69240e-01 | 3.68785e-01 | 3.68887e-01 | 1.233e-03 | 2.771e-04 | 1.491 |  | -- | non justifie (suite non monotone) |
| psi_max | 3.43878e-01 | 3.44171e-01 | 3.44468e-01 | 8.505e-04 | 8.637e-04 | -- | -- | -- | non justifie (aucune racine p dans [0.1,8]) |

## Geometrie n = 8

| observable | Q256 | Q512 | Q728 | Delta12 | Delta23 | p | phi_ext | GCI | statut |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| D_total | 3.28999e-02 | 3.65594e-02 | 3.77074e-02 | 1.001e-01 | 3.045e-02 | 0.951 | 4.05911e-02 | 9.5594e-02 | GCI justifié |
| D_wall | 2.21277e-02 | 2.59636e-02 | 2.71629e-02 | 1.477e-01 | 4.415e-02 | 0.982 | 3.00600e-02 | 1.3332e-01 | GCI justifié |
| D_core | 1.07722e-02 | 1.05958e-02 | 1.05446e-02 | 1.665e-02 | 4.858e-03 | 1.025 | 1.04269e-02 | 1.3946e-02 | GCI justifié |
| D_over_A | 3.35933e-03 | 3.31229e-03 | 3.29891e-03 | 1.420e-02 | 4.055e-03 | 1.065 | 3.26955e-03 | 1.1126e-02 | GCI justifié |
| E_k | 4.22060e-01 | 4.23304e-01 | 4.23720e-01 | 2.939e-03 | 9.804e-04 | 0.782 | 4.25028e-01 | 3.8591e-03 | GCI justifié |
| psi_max | 3.62764e-01 | 3.63229e-01 | 3.63369e-01 | 1.280e-03 | 3.852e-04 | 0.970 | 3.63712e-01 | 1.1803e-03 | GCI justifié |
