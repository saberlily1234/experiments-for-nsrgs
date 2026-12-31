# Experiments for Orthogonal Synchronization

Run the MATLAB examples from the project root. Both experiments compare GPM and NS-RGS. If [Manopt](https://github.com/NicolasBoumal/manopt) is on the MATLAB path, they also run the Riemannian trust-region solver (RTR).

## Synthetic data

`runSynthetic` draws a new set of noisy observations for each trial. The default run uses 120 orthogonal matrices of size 3 by 3 and four trials. `summary` reports the mean error and runtime for each method. `trials` keeps the individual results.

```matlab
cd(fullfile('experiments','english'))
[summary, trials] = runSynthetic();
disp(summary)
```

## Lucy

From the same MATLAB session, run the comparison on 168 overlapping fragments of the Lucy mesh. The two plots show the rotation residuals and the position error at each vertex.

```matlab
lucy = runLucy();
disp(lucy.summary)
scans.plotResiduals(lucy)
scans.plotHeatmaps(lucy)
```

`runLucy()` reads `lucy_fragments.mat` and `gaussian_noise_experiment.mat` from `experiments/original/`. These files contain the saved fragments and 2,628 noisy pairwise observations. The reference rotation for every fragment is the identity.

To sample new fragments and draw fresh noise, use `runLucy(Rebuild=true, Seed=2)`. This reads the downsampled mesh from `lucy_origin.mat` in the same directory. The number of observed pairs depends on how the fragments overlap.

### Optional mesh preparation

[dataInitialization.py](Lucy_data/dataInitialization.py) downloads the Lucy archive if needed, extracts it, and opens the mesh in Mayavi. [downsampled.py](Lucy_data/downsampled.py) uses Open3D to reduce the mesh to about 276,100 triangles and writes `Lucy_downsampled_276K.ply`. Both scripts leave the MATLAB data files unchanged.
