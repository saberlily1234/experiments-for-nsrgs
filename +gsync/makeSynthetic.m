function [A, Z, M] = makeSynthetic(n, d, sigma, p)
%MAKESYNTHETIC Sample noisy pairwise measurements on O(d).
%   Z stacks n orthogonal d-by-d blocks. Each pair appears in the
%   symmetric mask M with probability p. For observed pairs,
%   A_ij = Z_i*Z_j' + sigma*W_ij, where W_ij has standard normal entries.
%   Missing blocks and diagonal blocks are zero.

Z = zeros(n*d, d);
for i = 1:n
    [Q, ~] = qr(randn(d));
    Z((i-1)*d + (1:d), :) = Q;
end

% Dividing by sqrt(2) keeps the off-diagonal noise variance at sigma^2.
W = randn(n*d);
W = (W + W') / sqrt(2) * sigma;
A = Z * Z' + W;
clear W

% Sample each edge once. Mask one block row at a time to save memory.
upper = triu(rand(n) < p, 1);
M = double(upper | upper');
for i = 1:n
    missing = repelem(~M(i, :), d);
    A((i-1)*d + (1:d), missing) = 0;
end
end
