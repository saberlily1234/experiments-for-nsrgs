function fragments = makeFragments(V, F, count, radiusRatio)
%MAKEFRAGMENTS Cut overlapping patches around randomly chosen mesh vertices.
%   Sample centers without replacement. The radius is radiusRatio times
%   the diagonal of the mesh bounding box.
%   Each fragment stores vertices V and local triangle indices F.
%   global_indices maps its vertices back to rows of the input V.

arguments
    V {mustBeFloat,mustBeNonempty,mustBeReal,mustBeFinite,mustHaveThreeColumns}
    F {mustHaveThreeColumns,mustFitVertexCount(F,V)}
    count (1,1) {mustFitVertexCount(count,V)}
    radiusRatio (1,1) {mustBeNumeric,mustBeReal,mustBeFinite,mustBePositive}
end

n = size(V, 1);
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

function mustHaveThreeColumns(X)
if ~ismatrix(X) || size(X, 2) ~= 3
    error('scans:MeshShape', 'Expected a matrix with three columns.');
end
end

function mustFitVertexCount(x, V)
mustBeNumeric(x);
mustBeInteger(x);
mustBeInRange(x, 1, size(V, 1));
end
