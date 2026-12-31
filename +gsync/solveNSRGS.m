function [X, seconds] = solveNSRGS(A, M, X0, stepP, newtonSteps)
%SOLVENSRGS Run Riemannian gradient iterations with Newton-Schulz updates.
%   M marks the observed blocks of A. Each gradient step of size
%   1/(n*stepP) is followed by newtonSteps polar iterations (default 1).
%   X contains the resulting approximately orthogonal blocks. The timer
%   covers the iteration loop.

arguments
    A
    M
    X0
    stepP (1,1) {mustBeNumeric,mustBeFinite,mustBePositive}
    newtonSteps (1,1) {mustBeNumeric,mustBeInteger,mustBePositive} = 1
end

n = size(M, 1);
d = size(X0, 2);
mu = 1 / n / stepP;
X = X0;
normA2 = norm(A, 'fro')^2;
previous = inf;

timer = tic;
for iter = 1:100
    % Each page holds one block. The tangent direction is (G_i - X_i*G_i'*X_i)/2.
    G = (n-1) * X - A * X;
    blocks = permute(reshape(X', d, d, n), [2 1 3]);
    gradient = permute(reshape(G', d, d, n), [2 1 3]);
    cross = pagemtimes(gradient, 'transpose', blocks, 'none');
    blocks = blocks - (mu/2) * (gradient - pagemtimes(blocks, cross));

    % Approximate the polar factors of all blocks in one batch.
    for j = 1:newtonSteps
        gram = pagemtimes(blocks, 'transpose', blocks, 'none');
        blocks = 0.5 * pagemtimes(blocks, 3*eye(d) - gram);
    end
    X = reshape(permute(blocks, [2 1 3]), d, [])';

    % We cannot assume exact orthogonality here. With V(:,i) = vec(X_i'*X_i),
    % <V,V*M> sums ||X_i*X_j'||_F^2 over the observed pairs.
    V = reshape(pagemtimes(blocks, 'transpose', blocks, 'none'), d*d, n);
    loss = normA2 - 2 * trace(X' * (A * X)) + sum(dot(V, V * M));
    if ~isfinite(loss)
        error('gsync:NSDiverged', 'The NS-RGS loss reached NaN or Inf. Check the observations and step size.');
    end
    if iter > 1 && (loss <= 0 || abs(previous - loss) < 1e-8 * loss)
        break
    end
    previous = loss;
end
seconds = toc(timer);
end
