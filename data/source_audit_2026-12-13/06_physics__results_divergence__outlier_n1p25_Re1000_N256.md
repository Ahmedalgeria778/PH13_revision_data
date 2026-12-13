# Discrete-divergence outlier at N=256: n=1.25, Re=1000

- max |div u| = 2.7239 at (x,y)=(0.9765,0.0118)
- median |div u| = 2.5716e-04
- 99th percentile |div u| = 4.4661e-02
- rank of max|div| among the 50 N=256 cases: 1/50
- median of per-case max|div| (50): 2.4302
- maximum per-case max|div| (50): 2.7239

## N=128 counterpart (same stencil)

- source: se_n1p25_Re1000_N128.npz
- max |div u| = 1.6665
- median |div u| = 3.2751e-04
- D/A = 1.357297e-02

## Sensitivity of D/A to removal of the worst cells (N=256)

| cells removed | D/A | relative change |
|---|---|---|
| 0 | 1.724906e-02 | +0.000 % |
| 1 | 1.723751e-02 | -0.067 % |
| 2 | 1.722326e-02 | -0.150 % |
| 5 | 1.706632e-02 | -1.059 % |
| 10 | 1.701827e-02 | -1.338 % |
| 20 | 1.680528e-02 | -2.573 % |
