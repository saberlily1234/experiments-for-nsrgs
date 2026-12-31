function result = solve(data, options, recut)
%SOLVE Build the Lucy observation mask and run the selected solvers.
%   With new fragments, the leading eigenvalues can be close together.
%   Set recut=true to use a tighter tolerance or a full eigendecomposition.

n = numel(data.fragments);
edges = data.edges;
M = full(sparse(edges(:,1), edges(:,2), 1, n, n));
M = double(M | M');
result = gsync.compareMethods(data.A, data.Z, M, options.StepP, ...
    NewtonSteps=options.NewtonSteps, IncludeRTR=options.IncludeRTR, ...
    RandomRTR=options.RandomRTR, AccurateInit=recut);
result.fragments = data.fragments;
result.Z = data.Z;
result.A = data.A;
result.edges = edges;
result.density = nnz(M) / (n * (n-1));
result.sigma = data.sigma;
result.stepP = options.StepP;
end
