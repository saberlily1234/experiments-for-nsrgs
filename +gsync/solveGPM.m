function [X, seconds] = solveGPM(A, M, X0)
%SOLVEGPM Run the generalized power method with exact block projections.
%   M marks the observed blocks of the symmetric matrix A. Both X0 and X
%   stack n orthogonal d-by-d blocks. The timer covers the iteration loop.

n = size(M, 1);
d = size(X0, 2);
X = X0;
% Each observed pair contributes ||X_i*X_j'||_F^2 = d to the loss.
constant = norm(A, 'fro')^2 + d * sum(M, 'all');
previous = inf;
timer = tic;
for iter = 1:100
    B = A * X;
    % Check the loss before projecting so we can reuse A*X.
    loss = constant - 2 * sum(dot(X, B));
    if iter > 1 && (loss <= 0 || abs(previous - loss) < 1e-8 * loss)
        break
    end
    previous = loss;

    % The GPM benchmark times one SVD per block.
    for i = 1:n
        rows = (i-1)*d + (1:d);
        [U, ~, V] = svd(B(rows, :));
        X(rows, :) = U * V';
    end
end
seconds = toc(timer);
end
