function result = compareMethods(A, Z, M, stepP, options)
%COMPAREMETHODS Run GPM, NS-RGS and optionally RTR on the same observations.
%   M marks observed block pairs. The NS-RGS step size is 1/(n*stepP).
%   Row k of result.summary corresponds to estimates{k}, aligned{k}
%   and residuals(:,k). Solver times exclude initialization and scoring.
%   result.initialSeconds records the cost of the shared spectral start.

arguments
    A
    Z
    M
    stepP
    options.AccurateInit (1,1) logical = false
    options.NewtonSteps (1,1) double {mustBeInteger,mustBePositive} = 1
    options.IncludeRTR (1,1) logical = gsync.hasManopt()
    options.RandomRTR (1,1) logical = false
end

d = size(Z, 2);
n = size(M, 1);
if ~isequal(size(A), [n*d n*d]) || size(Z, 1) ~= n*d || ~isequal(size(M), [n n])
    error('gsync:Dimensions', 'A must be nd-by-nd, Z nd-by-d, and M n-by-n.');
end
if nnz(M) == 0
    error('gsync:EmptyGraph', 'No pairs were observed. The solver needs at least one edge.');
elseif max(conncomp(graph(M))) > 1
    warning('gsync:Disconnected', 'The graph is disconnected. Relative transforms can only be recovered within each component.');
end

timer = tic;
X0 = gsync.spectralInit(A, d, options.AccurateInit);
result.initialSeconds = toc(timer);

methods = ["GPM"; "NS-RGS"];
if options.IncludeRTR
    methods = ["RTR"; methods];
end
count = numel(methods);
seconds = zeros(count, 1);
relativeError = zeros(count, 1);
result.estimates = cell(count, 1);
result.aligned = cell(count, 1);
result.residuals = zeros(n, count);
for k = 1:count
    switch methods(k)
        case "RTR"
            [X, seconds(k)] = gsync.solveRTR(A, X0, options.RandomRTR);
        case "GPM"
            [X, seconds(k)] = gsync.solveGPM(A, M, X0);
        case "NS-RGS"
            [X, seconds(k)] = gsync.solveNSRGS(A, M, X0, stepP, options.NewtonSteps);
    end
    result.estimates{k} = X;
    [relativeError(k), result.aligned{k}, result.residuals(:,k)] = ...
        gsync.evaluateEstimate(X, Z);
end
mse = mean(result.residuals.^2, 1)';
result.summary = table(methods, relativeError, seconds, mse, ...
    'VariableNames', {'Algorithm','RelativeError','Seconds','MSE'});
end
