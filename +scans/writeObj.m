function writeObj(result, method, filename)
%WRITEOBJ Export reconstructed fragments to a new OBJ file.
%   scans.writeObj(r, "NS-RGS", "lucy_ns.obj") keeps a separate copy
%   of each shared vertex for every fragment that contains it.

if isfile(filename)
    error('scans:FileExists', '"%s" already exists. Choose a different filename.', filename);
end
vertices = scans.reconstruct(result, method);
[fid, message] = fopen(filename, 'wt');
if fid < 0
    error('scans:OpenFile', 'Cannot open "%s" for writing. %s', filename, message);
end
closeFile = onCleanup(@() fclose(fid));

% Offset local fragment face indices to global OBJ vertex indices.
offset = 0;
for i = 1:numel(vertices)
    fprintf(fid, 'v %.12g %.12g %.12g\n', vertices{i}');
    fprintf(fid, 'f %d %d %d\n', result.fragments{i}.F' + offset);
    offset = offset + size(vertices{i}, 1);
end
[message, code] = ferror(fid);
if code ~= 0
    error('scans:WriteFile', 'Could not finish writing "%s". %s', filename, message);
end
end
