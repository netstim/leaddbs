function ea_setpath(options)
% Set or unset MATLAB search path for Lead-DBS
%
% When set the path, some subfolders (e.g. mambaforge) will be ignored.
% When unset the path, only Lead-DBS root folder will be kept, subfolders
% will be removed.

arguments
    options.unset {mustBeNumericOrLogical} = false
end

leaddbsRoot = erase(ea_getearoot, filesep + textBoundary('end'));
templatesDir = fullfile(leaddbsRoot, 'templates');
electrodeModelsDir = fullfile(templatesDir, 'electrode_models');
extDir = fullfile(leaddbsRoot, 'ext_libs');
fastsurferDir = fullfile(extDir, 'fastsurfer');
surficeDir = fullfile(extDir, 'surfice');

rootSubDirs = listDir(leaddbsRoot, excludeDirs = {'ext_libs', 'release', 'connectomes', 'templates'});
templatesSubDirs = listDir(templatesDir, excludeDirs = {'space', 'electrode_models'});
extSubDirs = listDir(extDir, excludeDirs = {'mambaforge', 'SlicerNetstim', 'fastsurfer', 'surfice'}, excludePrefix = {'SlicerForLeadDBS'});
surficeSubDirs = listDir(surficeDir, excludeDirs = {'surfice.app'});

dirToAdd = strjoin({leaddbsRoot, templatesDir, electrodeModelsDir, extDir, fastsurferDir, surficeDir}, pathsep);
subdirsToAdd = strjoin(cellfun(@genpath, [rootSubDirs; templatesSubDirs; extSubDirs; surficeSubDirs], 'Uni', 0), pathsep);

finalPath = strjoin({dirToAdd, subdirsToAdd}, pathsep);

currentPaths = strsplit(path, pathsep)';
existingSubPaths = currentPaths(startsWith(currentPaths, [leaddbsRoot, filesep], 'IgnoreCase', ispc));

if options.unset
    if ~isempty(existingSubPaths)
        rmpath(strjoin(existingSubPaths, pathsep));
    end
else
    targetPaths = strsplit(finalPath, pathsep)';
    targetPaths(cellfun('isempty', targetPaths)) = [];
    if ispc
        stalePaths = existingSubPaths(~ismember(lower(existingSubPaths), lower(targetPaths)));
    else
        stalePaths = setdiff(existingSubPaths, targetPaths);
    end
    if ~isempty(stalePaths)
        rmpath(strjoin(stalePaths, pathsep));
    end
    addpath(finalPath);
end

savepath;
rehash toolboxcache;


function subDirs = listDir(inputDir, opts)
% List subfolders and filter unwanted based on exact name or prefix

arguments
    inputDir {mustBeFolder}
    opts.excludeDirs {mustBeText} = string.empty
    opts.excludePrefix {mustBeText} = string.empty
end

defaultPrefix = {'.', '@', '+'};
excludePrefix = [reshape(cellstr(opts.excludePrefix), 1, []), defaultPrefix];
excludeDirs = [reshape(cellstr(opts.excludeDirs), 1, []), {'private'}];

subDirs = dir(inputDir);
dirNames = {subDirs.name}';
subDirs(~[subDirs.isdir]' | ismember(dirNames, excludeDirs) | startsWith(dirNames, excludePrefix)) = [];
subDirs = fullfile({subDirs.folder}', {subDirs.name}');
