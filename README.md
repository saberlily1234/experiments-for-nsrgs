# Experiments for Orthogonal Synchronization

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
