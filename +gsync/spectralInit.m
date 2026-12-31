function X0 = spectralInit(A, d, accurate)
%SPECTRALINIT Form the initial estimate from the d leading eigenvectors of A.
%   Each d-by-d block of X0 lies in O(d). Set accurate=true for repeated
%   or closely spaced eigenvalues, where a loose eigs tolerance can miss
%   a leading direction.

if nargin < 3
    accurate = false;
end
n = size(A, 1) / d;
if accurate && size(A, 1) <= 1024
    [basis, values] = eig(full(A), 'vector');
    [~, indices] = maxk(values, d);
    V = basis(:, indices);
else
    opts.maxit = 300;
    if ~accurate
        opts.tol = 1e-2;
    end
    [V, ~, flag] = eigs(A, d, 'largestreal', opts);
    if flag ~= 0
        error('gsync:SpectralInit', 'Spectral initialization failed to converge. Check the observation matrix and spectral gap.');
    end
end
X0 = gsync.projectBlocks(sqrt(n) * V);
end
