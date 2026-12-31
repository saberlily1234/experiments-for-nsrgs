function [relativeError, aligned, residuals] = evaluateEstimate(X, Z)
%EVALUATEESTIMATE Compute the relative Gram error and align X with Z.
%   X has size nd-by-r with r >= d. The reference Z and the aligned
%   estimate have size nd-by-d. For block i, the residual is the
%   Frobenius norm of aligned_i - Z_i.

d = size(Z, 2);
% The common Q in [Z X] = Q*[Rz Rx] drops out of both Frobenius norms.
% This keeps the Gram matrices small and scores RTR at its original rank.
[~, R] = qr([Z X], 0);
Rz = R(:, 1:d);
Rx = R(:, d+1:end);
reference = Rz * Rz';
relativeError = norm(reference - Rx*Rx', 'fro') / norm(reference, 'fro');

if size(X, 2) > d
    [left, ~, ~] = svd(X, 'econ');
    X = gsync.projectBlocks(left(:, 1:d));
end

% Fit one orthogonal right factor for all blocks by Procrustes alignment.
[U, ~, V] = svd(X' * Z);
aligned = X * (U * V');
squaredRows = sum((aligned - Z).^2, 2);
residuals = sqrt(sum(reshape(squaredRows, d, []), 1))';
end
