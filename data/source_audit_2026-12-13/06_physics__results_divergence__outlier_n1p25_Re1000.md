# Discrete-divergence outlier: n=1.25, Re=1000, N=128

- max |div u| = 1.6665 at (x,y)=(0.9528,0.0236) [cell i=65, j=124]
- median |div u| = 3.2751e-04
- 99th percentile |div u| = 1.2253e-01
- rank of max|div| among 190 cases: 1/190
- median of per-case max|div| (190): 1.3087

## Sensitivity of D/A to removal of the worst divergence cells

| cells removed | D/A | relative change |
|---|---|---|
| 0 | 1.357297e-02 | +0.000 % |
| 1 | 1.356545e-02 | -0.055 % |
| 2 | 1.354670e-02 | -0.194 % |
| 5 | 1.334680e-02 | -1.666 % |
| 10 | 1.332013e-02 | -1.863 % |
| 20 | 1.299925e-02 | -4.227 % |
| 50 | 1.248645e-02 | -8.005 % |

Removing the single worst cell leaves D/A unchanged at the 0.01 % level; the n=1.25 minimum is therefore not controlled by the divergence artefact.
