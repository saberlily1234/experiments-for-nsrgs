function [Y, seconds] = solveRTR(A, X0, randomStart)
%SOLVERTR Run the Riemannian staircase with Manopt's trust-region solver.
%   [Y, seconds] = gsync.solveRTR(A, X0) starts at [X0, 0]. Set the third
%   argument to true for a random start. Each d-by-r block of Y has
%   orthonormal rows. seconds sums the times reported by trustregions.

arguments
    A
    X0
    randomStart (1,1) {mustBeA(randomStart,'logical')} = false
end

[nd, d] = size(X0);
n = nd / d;
if d == 0 || n < 1 || mod(nd, d) ~= 0 || ~isequal(size(A), [nd, nd])
    error('gsync:InvalidRTRSize', 'X0 must be nd-by-d and A must be nd-by-nd.');
end
if ~gsync.hasManopt()
    error('gsync:MissingManopt', 'Add Manopt to the MATLAB path to run RTR.');
end

% For d = 1 or 2, the schedule d+1, d+2, 2d has fewer than three levels.
ranks = unique([d+1, min(d+2, 2*d), 2*d]);
if randomStart
    Y = randn(nd, ranks(1));
    for i = 1:n
        rows = (i-1)*d + (1:d);
        [Q, ~] = qr(Y(rows, :)', 0);
        Y(rows, :) = Q';
    end
else
    Y = [X0, zeros(nd, 1)];
end

seconds = 0;
options.verbosity = 0;
options.tolgradnorm = 1e-6;
for k = 1:numel(ranks)
    r = ranks(k);
    % Manopt expects orthonormal columns, so U(:,:,i) holds Y_i'.
    toY = @(U) reshape(U, r, nd)';
    toU = @(Z) reshape(Z', r, d, n);
    % For -tr(Y'*A*Y), the Euclidean gradient and Hessian both apply -2*A.
    cost = @(Z) -sum(Z .* (A * Z), 'all');
    derivative = @(U) toU(-2 * (A * toY(U)));
    problem.M = stiefelfactory(r, d, n);
    problem.cost = @(U) cost(toY(U));
    problem.egrad = derivative;
    problem.ehess = @(U, V) derivative(V);
    [U, ~, info] = trustregions(problem, toU(Y), options);
    if ~isempty(info)
        seconds = seconds + info(end).time;
    end
    Y = toY(U);

    [v, lambdaMin] = smallestDualEigenpair(A, Y, d, n);
    if lambdaMin >= -1e-5
        return
    end
    if k == numel(ranks)
        warning('gsync:RTRRankLimit', ...
            'RTR reached the rank limit of %d. The smallest dual eigenvalue is %.3g.', r, lambdaMin);
        return
    end

    % Step along the negative curvature direction in a new column,
    % then restore orthonormal rows in each block.
    Y = [Y, zeros(nd, ranks(k+1)-r)]; %#ok<AGROW>
    Y(:, r+1) = 0.1 * v;
    for i = 1:n
        rows = (i-1)*d + (1:d);
        [L, ~, R] = svd(Y(rows, :)', 'econ');
        Y(rows, :) = R * L';
    end
end
end

function [v, lambdaMin] = smallestDualEigenpair(A, Y, d, n)
% Lambda consists of the symmetrized diagonal blocks of A*Y*Y'.
nd = n*d;
AY = A * Y;
blocks = zeros(d, d, n);
for i = 1:n
    rows = (i-1)*d + (1:d);
    block = AY(rows, :) * Y(rows, :)';
    blocks(:, :, i) = (block + block') / 2;
end
% Assemble all diagonal blocks in one sparse call.
rowIds = repmat(reshape(1:nd, d, 1, n), 1, d, 1);
colIds = permute(rowIds, [2 1 3]);
Lambda = sparse(rowIds(:), colIds(:), blocks(:), nd, nd);
if nd <= 20
    % For small matrices, solve the eigenproblem directly.
    [V, values] = eig(full(Lambda) - full(A), 'vector');
    [lambdaMin, index] = min(values);
    v = V(:, index);
else
    % Apply the dual matrix Lambda - A without storing a dense copy.
    opts.issym = true;
    opts.isreal = true;
    opts.maxit = 1000;
    [v, lambdaMin, flag] = eigs(@(x) Lambda*x - A*x, nd, 1, 'smallestreal', opts);
    if flag ~= 0
        error('gsync:RTREigenpair', 'eigs did not converge while computing the smallest eigenvalue of the RTR dual matrix.');
    end
end
end
