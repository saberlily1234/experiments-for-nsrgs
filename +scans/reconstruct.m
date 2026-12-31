function [vertices, errors] = reconstruct(result, method)
%RECONSTRUCT Recover fragment coordinates from the aligned rotation estimates.
%   [vertices, errors] = scans.reconstruct(r, "GPM") returns one cell per
%   fragment in each output. errors{i} gives the Euclidean distance from
%   each reconstructed vertex to its original position.

k = find(result.summary.Algorithm == string(method), 1);
if isempty(k)
    error('scans:MissingMethod', 'No results for %s. Choose a method listed in result.summary.Algorithm.', method);
end
X = result.aligned{k};
n = numel(result.fragments);
vertices = cell(n, 1);
errors = cell(n, 1);
for i = 1:n
    rows = (i-1)*3 + (1:3);
    original = result.fragments{i}.V;
    % The mesh stores global coordinates. Rotate into the local frame with
    % the reference rotation, then back with the estimate.
    local = original * result.Z(rows, :)';
    vertices{i} = local * X(rows, :);
    if nargout > 1
        errors{i} = vecnorm(vertices{i} - original, 2, 2);
    end
end
end
