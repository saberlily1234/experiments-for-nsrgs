function [summary, trials] = runSynthetic(options)
%RUNSYNTHETIC Compare solvers on noisy observations of orthogonal matrices.
%   [summary, trials] = runSynthetic() returns per-method averages and
%   one row per method and trial. Each trial draws a new problem.
%
%   P is the probability of observing a pair. NewtonSteps counts the
%   Newton-Schulz steps per NS-RGS iteration. If Manopt is on the path,
%   RTR shares the spectral start unless RandomRTR is true.
%
%   runSynthetic(N=500, D=25, Sigma=0.02, P=1, Trials=10, IncludeRTR=false)

arguments
    options.N (1,1) double {mustBeInteger,mustBeGreaterThan(options.N,1)} = 120
    options.D (1,1) double {mustBeInteger,mustBePositive} = 3
    options.Sigma (1,1) double {mustBeFinite,mustBeNonnegative} = 0.1
    options.P (1,1) double {mustBePositive,mustBeLessThanOrEqual(options.P,1)} = 0.5
    options.Trials (1,1) double {mustBeInteger,mustBePositive} = 4
    options.Seed (1,1) double {mustBeInteger,mustBeNonnegative} = 1
    options.NewtonSteps (1,1) double {mustBeInteger,mustBePositive} = 1
    options.IncludeRTR (1,1) logical = gsync.hasManopt()
    options.RandomRTR (1,1) logical = false
end

% Restore the caller's random stream even if a trial fails.
prior = rng;
restore = onCleanup(@() rng(prior));
rng(options.Seed, 'twister');

records = cell(options.Trials, 1);
for t = 1:options.Trials
    [A, Z, M] = gsync.makeSynthetic(options.N, options.D, options.Sigma, options.P);
    result = gsync.compareMethods(A, Z, M, options.P, NewtonSteps=options.NewtonSteps, ...
        IncludeRTR=options.IncludeRTR, RandomRTR=options.RandomRTR);
    row = result.summary;
    row.Trial = repmat(t, height(row), 1);
    row.InitialSeconds = repmat(result.initialSeconds, height(row), 1);
    records{t} = row;
    clear A
end

% Each column of values holds one trial, with methods in the same order.
trials = vertcat(records{:});
summary = result.summary;
for name = ["RelativeError", "Seconds", "MSE"]
    values = reshape(trials.(name), height(summary), []);
    summary.(name) = mean(values, 2);
end
end
