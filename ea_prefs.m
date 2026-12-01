function prefs = ea_prefs(patientname, context)

if ~exist('patientname', 'var')
    patientname = '';
end

% 'normal' context by default. If context is not 'normal' (cluster run or
% exported job case), 'machine' settings will not be added to 'prefs' here.
% The value will be read from options.prefs.machines.
if ~exist('context', 'var')
    context = 'normal';
end

persistent cacheMap cachedRawU cachedRawMat cachedRawDefU cachedRawDefMat defaultMachine colormapChecked

ufile = ea_prefspath(ea_prefsext);
ufileMat = ea_prefspath('mat');
defFile = [ea_getearoot, 'common', filesep, 'ea_prefs_default', ea_prefsext];
defFileMat = [ea_getearoot, 'common', filesep, 'ea_prefs_default.mat'];

if ~isfile(ufile)
    copyfile(defFile, ufile, 'f');
end

if ~isfile(ufileMat)
    copyfile(defFileMat, ufileMat, 'f');
end

rawU = readRawBytes(ufile);
rawMat = readRawBytes(ufileMat);
rawDefU = readRawBytes(defFile);
rawDefMat = readRawBytes(defFileMat);

userFileChanged = isempty(cacheMap) || ~isequal(rawU, cachedRawU);
matFileChanged = isempty(cacheMap) || ~isequal(rawMat, cachedRawMat);
defFileChanged = isempty(cacheMap) || ~isequal(rawDefU, cachedRawDefU);
defMatChanged = isempty(cacheMap) || ~isequal(rawDefMat, cachedRawDefMat);

if userFileChanged || matFileChanged || defFileChanged || defMatChanged
    cacheMap = containers.Map('KeyType', 'char', 'ValueType', 'any');
end

cacheKey = [char(patientname), '|', char(context)];
if isKey(cacheMap, cacheKey)
    prefs = cacheMap(cacheKey);
    return;
end

% get default prefs
if defFileChanged && ~isdeployed
    clear ea_prefs_default;
end
dprefs = ea_prefs_default(patientname);
if isempty(defaultMachine) || defMatChanged
    defaultMachine = load(defFileMat);
end
dmachine = defaultMachine;

% Check default auto colormap setting once
if isempty(colormapChecked)
    colormapChecked = true;
    try
        feval(dprefs.d3.roi.defaultcolormap, 1);
    catch
        ea_cprintf('CmdWinWarnings', 'Default auto colormap was not set properly, fallback to ''turbo'' now.\n');
        ea_setprefs('d3.roi.defaultcolormap', 'turbo', 'user');
        userFileChanged = true;
    end
end

% load user prefs
try
    if ~isdeployed
        % Evaluate user prefs from ~/.leaddbs without mutating the global MATLAB search path.
        pdir = ea_prefsdir;
        oldDir = pwd;
        cleanupDir = onCleanup(@() cd(oldDir));
        cd(pdir);
        if userFileChanged
            clear ea_prefs_user;
        end
        uprefs = ea_prefs_user(patientname);
        clear cleanupDir;
        umachine = load(ufileMat);
    else
        fid = fopen(ea_prefspath('json'),'rt');
        uprefs = jsondecode(fread(fid,'*char')'); fclose(fid);
        umachine = load(ufileMat);
    end
catch ME
    prefs=dprefs; % it seems user-defined prefs cannot be loaded.
    warning(ME.message);
    return
end

% combine default prefs and user prefs
prefs = combinestructs(dprefs, uprefs);

% add machine prefs only when lead task is not running on a cluster or with
% exported job file. In both cases, machine prefs will be defined in
% options.prefs.machine.
if strcmp(context, 'normal')
    prefs.machine = combinestructs(dmachine.machine, umachine.machine);
end

% legacy code support for gl/l normalized file differentiation:
prefs.prenii=prefs.gprenii;
prefs.tranii=prefs.gtranii;
prefs.cornii=prefs.gcornii;
prefs.sagnii=prefs.gsagnii;
prefs.ctnii=prefs.gctnii;

if userFileChanged
    rawU = readRawBytes(ufile);
end
cachedRawU = rawU;
cachedRawMat = rawMat;
cachedRawDefU = rawDefU;
cachedRawDefMat = rawDefMat;
if isempty(cacheMap)
    cacheMap = containers.Map('KeyType', 'char', 'ValueType', 'any');
end
cacheMap(cacheKey) = prefs;


function raw = readRawBytes(fpath)
fid = fopen(fpath, 'rb');
if fid < 0
    raw = uint8([]);
    return;
end
raw = fread(fid, '*uint8');
fclose(fid);


function prefs = combinestructs(prefs, uprefs)

ufn = fieldnames(uprefs);

% Handle struct arrays of different sizes
if length(uprefs) > length(prefs)
    prefs = cat(prefs, uprefs(length(prefs)+1:end));
end

% Iterate through struct array. Most prefs are a single struct, not an array.
for sa_ix = 1:length(uprefs)
    for fn_ix = 1:length(ufn)
        fn = ufn{fn_ix};
        if isstruct(uprefs(sa_ix).(fn)) && isfield(prefs(sa_ix), fn)
            prefs(sa_ix).(fn) = combinestructs(prefs(sa_ix).(fn), uprefs(sa_ix).(fn));
        else
            prefs(sa_ix).(fn) = uprefs(sa_ix).(fn);
        end
    end
end
