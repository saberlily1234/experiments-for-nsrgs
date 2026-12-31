function fragments = makeFragments(V, F, count, radiusRatio)
%MAKEFRAGMENTS Cut overlapping patches around randomly chosen mesh vertices.
%   Sample centers without replacement. The radius is radiusRatio times
%   the diagonal of the mesh bounding box.
%   Each fragment stores vertices V and local triangle indices F.
%   global_indices maps its vertices back to rows of the input V.

    n = size(V, 1);
    validateattributes(V, {'double','single'}, {'ncols',3,'nonempty','real','finite'});
    validateattributes(F, {'numeric'}, {'ncols',3,'integer','positive','<=',n});
    validateattributes(count, {'numeric'}, {'scalar','integer','positive','<=',n});
    validateattributes(radiusRatio, {'numeric'}, {'scalar','real','positive','finite'});

    radius = radiusRatio * norm(max(V, [], 1) - min(V, [], 1));
    if radius == 0
        error('scans:ZeroExtent', 'All mesh vertices coincide, so the fragment radius is zero.');
    end
    centers = randperm(n, count);
    fragments = cell(count, 1);
    for i = 1:count
        delta = V - V(centers(i), :);
        ids = find(sum(delta.^2, 2) < radius^2);

        % A zero index marks a face with at least one vertex outside the sphere.
        localIndex = zeros(n, 1);
        localIndex(ids) = 1:numel(ids);
        faces = reshape(localIndex(F), size(F));
        fragments{i} = struct('V', V(ids, :), 'F', faces(all(faces > 0, 2), :), ...
                              'global_indices', ids);
    end
end
