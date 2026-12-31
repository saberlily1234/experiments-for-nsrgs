function [A, Z, edges] = makeObservations(fragments, sigma, threshold, useIdentity)
%MAKEOBSERVATIONS Add Gaussian noise to relative rotations on the overlap graph.
%   Overlap is the fraction of the smaller fragment's vertices shared
%   by both fragments. An edge exists when overlap exceeds threshold.
%   Z stacks the reference rotations. Set useIdentity to true for Lucy
%   or false to draw random rotations. Each row [i,j] of edges has i < j.
%   Each observed block of A has Gaussian noise with standard deviation
%   sigma. Unobserved and diagonal blocks are zero.

    validateattributes(fragments, {'cell'}, {'vector','nonempty'});
    validateattributes(sigma, {'numeric'}, {'scalar','real','nonnegative','finite'});
    validateattributes(threshold, {'numeric'}, {'scalar','>=',0,'<=',1});
    validateattributes(useIdentity, {'numeric','logical'}, {'scalar','binary'});
    n = numel(fragments);

    % The (i,j) entry of membership'*membership counts shared vertices.
    ids = cellfun(@(f) f.global_indices(:), fragments(:), 'UniformOutput', false);
    sizes = cellfun(@numel, ids);
    if any(sizes == 0)
        error('scans:EmptyFragment', 'Each fragment needs at least one vertex to compute overlap.');
    end
    membership = sparse(double(vertcat(ids{:})), repelem((1:n)', sizes), 1);
    overlap = full(membership' * membership) ./ min(sizes, sizes');
    [i, j] = find(triu(overlap > threshold, 1));
    edges = sortrows([i(:), j(:)]);

    Z = repmat(eye(3), n, 1);
    if ~useIdentity
        for k = 1:n
            [Q, ~] = qr(randn(3));
            if det(Q) < 0
                Q(:, 1) = -Q(:, 1);
            end
            Z(3*k-2:3*k, :) = Q;
        end
    end

    % Draw noise once per edge and set A_ji = A_ij'.
    A = zeros(3*n);
    for k = 1:size(edges, 1)
        rows = 3*edges(k, 1) + (-2:0);
        cols = 3*edges(k, 2) + (-2:0);
        block = Z(rows, :) * Z(cols, :)' + sigma * randn(3);
        A(rows, cols) = block;
        A(cols, rows) = block';
    end
end
