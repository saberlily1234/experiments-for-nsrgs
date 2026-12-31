function tests = testExperiments
%TESTEXPERIMENTS Run the synthetic and Lucy tests with runtests('tests').
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
state = rng;
testCase.addTeardown(@() rng(state));
end

function testSyntheticData(testCase)
% The mask zeros out whole blocks, including the diagonal.
rng(3, 'twister');
[A, Z, M] = gsync.makeSynthetic(24, 3, 0, 0.6);
verifyEqual(testCase, M, M');
verifyEqual(testCase, diag(M), zeros(24,1));
verifyEqual(testCase, A, kron(M, ones(3)) .* (Z*Z'), 'AbsTol',1e-13);
verifyEqual(testCase, gsync.projectBlocks(Z), Z, 'AbsTol',1e-13);
end

function testNoiselessRecovery(testCase)
% The top three eigenvalues coincide on a complete, noiseless graph.
summary = runSynthetic(N=24, D=3, Sigma=0, P=1, Trials=1, IncludeRTR=false);
verifyLessThan(testCase, max(summary.RelativeError), 1e-10);
end

function testSyntheticTrials(testCase)
state = rng;
[summary, trials] = runSynthetic(N=36, D=4, P=0.8, Trials=2, IncludeRTR=false);
verifyEqual(testCase, rng, state);
verifyEqual(testCase, summary.Algorithm, ["GPM";"NS-RGS"]);
verifyEqual(testCase, trials.Trial, [1;1;2;2]);
verifyEqual(testCase, summary.RelativeError, mean(reshape(trials.RelativeError,2,2),2));
verifyLessThan(testCase, max(summary.RelativeError), 0.1);
end

function testAlignment(testCase)
% O(d) allows a global reflection. The extra column mimics an RTR factor.
Z = repmat(eye(3), 8, 1);
X = [Z * diag([1 1 -1]), zeros(24, 1)];
[relative, aligned, residuals] = gsync.evaluateEstimate(X, Z);
verifyLessThan(testCase, relative, 1e-12);
verifyEqual(testCase, aligned, Z, 'AbsTol',1e-12);
verifyLessThan(testCase, max(residuals), 1e-12);
end

function testLucyPair(testCase)
% Rebuild the graph from overlaps to check that the two data files match.
r = runLucy(IncludeRTR=false);
[~, Z, edges] = scans.makeObservations(r.fragments, 0, 0.15, true);
verifySize(testCase, r.A, [504 504]);
verifySize(testCase, edges, [2628 2]);
verifyEqual(testCase, r.edges, edges);
verifyEqual(testCase, r.Z, Z);
verifyEqual(testCase, r.sigma, 0.05);
for k = 1:height(r.summary)
    X = r.estimates{k};
    expected = norm(Z*Z' - X*X', 'fro') / norm(Z*Z', 'fro');
    verifyEqual(testCase, r.summary.RelativeError(k), expected, 'AbsTol',1e-12);
end
verifyLessThan(testCase, max(r.summary.RelativeError), 0.02);
verifyLucyReconstruction(testCase, r);
end

function testLucyRecut(testCase)
% With this seed, a loose eigensolver tolerance missed the third direction.
r = runLucy(Rebuild=true, Seed=2, IncludeRTR=false);
verifyEqual(testCase, numel(r.fragments), 168);
verifyLessThan(testCase, max(r.summary.RelativeError), 0.03);
end

function verifyLucyReconstruction(testCase, r)
% One triangle per fragment is enough to check the OBJ index offset.
r.fragments = r.fragments(1:2);
for i = 1:2
    f = r.fragments{i};
    r.fragments{i} = struct('V', f.V(f.F(1,:),:), 'F', [1 2 3]);
end
[vertices, errors] = scans.reconstruct(r, "NS-RGS");
X = r.aligned{r.summary.Algorithm == "NS-RGS"};
for i = 1:2
    V = r.fragments{i}.V;
    expected = V * X(3*i-2:3*i,:);  % Lucy's reference rotations are identities.
    verifyEqual(testCase, vertices{i}, expected, 'AbsTol',1e-10);
    verifyEqual(testCase, errors{i}, vecnorm(expected - V, 2, 2), 'AbsTol',1e-10);
end

tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
filename = fullfile(tmp.Folder, 'lucy.obj');
scans.writeObj(r, "NS-RGS", filename);
lines = readlines(filename);
verifyEqual(testCase, lines(startsWith(lines, "f ")), ["f 1 2 3"; "f 4 5 6"]);
values = extractAfter(lines(startsWith(lines, "v ")), 2);
verifyEqual(testCase, sscanf(strjoin(values), '%f', [3 Inf])', vertcat(vertices{:}), 'AbsTol',1e-8);
verifyError(testCase, @() scans.writeObj(r, "NS-RGS", filename), 'scans:FileExists');
end

function testOptionalRTR(testCase)
if gsync.hasManopt()
    result = runSynthetic(N=16, D=3, P=1, Sigma=0.02, Trials=1, IncludeRTR=true);
    verifyEqual(testCase, result.Algorithm(1), "RTR");
    verifyLessThan(testCase, result.RelativeError(1), 0.03);
else
    verifyError(testCase, @() runSynthetic(N=16, Trials=1, IncludeRTR=true), ...
        'gsync:MissingManopt');
end
end
