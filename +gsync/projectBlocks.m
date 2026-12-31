function X = projectBlocks(B)
%PROJECTBLOCKS Project each d-by-d block of B onto O(d).
%   For B_i = U*S*V', the nearest orthogonal block is U*V'.
%   Reflections are allowed.

d = size(B, 2);
% Reshaping B' puts B_i' on page i. Swap the first two axes to recover B_i.
blocks = permute(reshape(B', d, d, []), [2 1 3]);
[U, ~, V] = pagesvd(blocks);
projected = pagemtimes(U, 'none', V, 'transpose');
X = reshape(permute(projected, [2 1 3]), d, [])';
end
