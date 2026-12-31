# Experiments for Orthogonal Synchronization

Set the MATLAB current folder to the root of this repository. Both experiments compare GPM and NS-RGS. If [Manopt](https://github.com/NicolasBoumal/manopt) is on the MATLAB path, they also run the Riemannian trust-region solver (RTR).

## Synthetic data

```matlab
[summary, trials] = runSynthetic();
disp(summary)
```

## Lucy

The two plots show the rotation residuals and the position error at each vertex.

```matlab
lucy = runLucy();
disp(lucy.summary)
scans.plotResiduals(lucy)
scans.plotHeatmaps(lucy)
```

### Mesh preparation

[dataInitialization.py](Lucy_data/dataInitialization.py) downloads the Lucy dataset. [downsampled.py](Lucy_data/downsampled.py) uses Open3D to reduce the mesh.
