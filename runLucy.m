function result = runLucy(options)
%RUNLUCY Compare rotation estimates for 168 overlapping fragments of Lucy.
%   r = runLucy() uses the saved fragments and 2,628 noisy observations.
%   r = runLucy(Rebuild=true, Seed=7) samples new fragments from the
%   downsampled mesh and draws fresh noise. The edge count can change.
%
%   The NS-RGS step size is 1/(168*StepP), with StepP = 1 by default.
%   See r.density for the fraction of observed pairs.

arguments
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
source = fullfile(fileparts(mfilename('fullpath')), '..', 'original');

if options.Rebuild
    % Loading just V and F avoids a dependency on the surfaceMesh class.
    mesh = load(fullfile(source, 'lucy_origin.mat'), 'V', 'F');
    data.fragments = scans.makeFragments(mesh.V, mesh.F, 168, 0.10);
    data.sigma = 0.05;
    % Match the saved experiment's identity rotations and 15% overlap cutoff.
    [data.A, data.Z, data.edges] = scans.makeObservations( ...
        data.fragments, data.sigma, 0.15, true);
else
    % The files with the same names in original/lucy/ belong to a 368-fragment run.
    data = load(fullfile(source, 'gaussian_noise_experiment.mat'), ...
        'A', 'R_GT', 'edges', 'sigma', 'num_frags');
    geometry = load(fullfile(source, 'lucy_fragments.mat'), 'fragments');
    if data.num_frags ~= 168 || numel(geometry.fragments) ~= data.num_frags ...
            || size(data.edges, 1) ~= 2628
        error('scans:LucyData', 'Use the matching Lucy files for 168 fragments and 2,628 edges.');
    end
    data.Z = vertcat(data.R_GT{:});
    data.fragments = geometry.fragments;
end
result = scans.solve(data, options, options.Rebuild);
end
