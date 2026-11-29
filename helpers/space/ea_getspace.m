function space=ea_getspace

persistent cachedSpace cachedRaw

prefsPath = ea_prefspath('mat');
if ~isfile(prefsPath)
    copyfile([ea_getearoot,'common',filesep,'ea_prefs_default.mat'], prefsPath, 'f');
end

fid = fopen(prefsPath, 'rb');
if fid >= 0
    raw = fread(fid, '*uint8');
    fclose(fid);
else
    raw = uint8([]);
end

if ~isempty(cachedSpace) && ~isempty(raw) && isequal(raw, cachedRaw)
    space = cachedSpace;
    return;
end

s = load(prefsPath, 'machine');
space = s.machine.space;

cachedSpace = space;
cachedRaw = raw;
