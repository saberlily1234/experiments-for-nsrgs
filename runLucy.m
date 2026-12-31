function result = runLucy(options)
%RUNLUCY Compare rotation estimates for overlapping fragments of Lucy.
%   r = runLucy() loads lucy_fragments.mat and gaussian_noise_experiment.mat
%   from Lucy_data. Use runLucy(DataDir="path/to/data") to change folders.
%   r = runLucy(Rebuild=true, Seed=7) samples new fragments from
%   lucy_origin.mat and draws fresh noise.
%
%   For n fragments, the NS-RGS step size is 1/(n*StepP).
%   See r.density for the fraction of observed pairs.

arguments
    options.DataDir (1,1) string = fullfile(fileparts(mfilename('fullpath')), 'Lucy_data')
    options.Rebuild (1,1) logical = false
    options.Seed (1,1) double {mustBeInteger,mustBeNonnegative} = 2
    options.StepP (1,1) double {mustBeFinite,mustBePositive} = 1
    options.NewtonSteps (1,1) double {mustBeInteger,mustBePositive} = 1
    options.IncludeRTR (1,1) logical = gsync.hasManopt()
    options.RandomRTR (1,1) logical = false
end

prior = rng;
restore = onCleanup(@() rng(prior));
rng(options.Seed, 'twister');

if options.Rebuild
    mesh = load(fullfile(options.DataDir, 'lucy_origin.mat'), 'V', 'F');
    data.fragments = scans.makeFragments(mesh.V, mesh.F, 168, 0.10);
    data.sigma = 0.05;
    [data.A, data.Z, data.edges] = scans.makeObservations( ...
        data.fragments, data.sigma, 0.15, true);
else
    data = load(fullfile(options.DataDir, 'gaussian_noise_experiment.mat'), ...
        'A', 'R_GT', 'edges', 'sigma');
    geometry = load(fullfile(options.DataDir, 'lucy_fragments.mat'), 'fragments');
    data.Z = vertcat(data.R_GT{:});
    data.fragments = geometry.fragments;
end
result = scans.solve(data, options);
end
