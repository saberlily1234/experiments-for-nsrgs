function X0 = spectralInit(A, d)
%SPECTRALINIT Form the initial estimate from the d leading eigenvectors of A.

nd = size(A, 1);
[V, D, flag] = eigs(A, d, 'largestreal');
if flag ~= 0
    error('gsync:SpectralInit', 'Spectral initialization failed to converge.');
end
lambda = diag(D);
tol = nd * eps(max(abs(lambda)));
stream = RandStream('mt19937ar');
for k = 1:d-1
    [mu, i] = min(lambda);
    if max(lambda) - mu <= tol
        break
    end

    % Shift the selected eigenvalues to mu, leaving the orthogonal complement unchanged.
    B = @(x) A*x - V*((lambda - mu) .* (V'*x));
    opts.issym = true;
    opts.v0 = randn(stream, nd, 1);
    [v, theta, flag] = eigs(B, nd, 1, 'largestreal', opts);
    if flag ~= 0
        error('gsync:SpectralInit', 'The leading subspace check failed to converge.');
    end
    if theta <= mu + tol
        break
    end
    v = v - V*(V'*v);
    V(:, i) = v / norm(v);
    lambda(i) = theta;
end
X0 = gsync.projectBlocks(sqrt(nd/d) * V);
end
