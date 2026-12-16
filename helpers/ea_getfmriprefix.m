function [prefix, funcKey] = ea_getfmriprefix(subjId, refName, includeAcqDir)
% Build standardized BIDS filename prefix and struct key for an fMRI BOLD file.
% Entities are emitted in BIDS order (ses -> task -> [acq -> dir ->] run)
% regardless of their order in refName.
%
% By default geometric orientation acq tags (ax/cor/sag/iso) and dir are
% omitted to keep derived names concise, while custom semantic acq tags
% (e.g. dbson/dbsoff) are preserved. Pass includeAcqDir = true when
% disambiguating colliding runs.

if nargin < 3 || isempty(includeAcqDir)
    includeAcqDir = false;
end

subjId = regexprep(subjId, '^sub-', '');
prefixParts = {['sub-', subjId]};
keyParts = {};

if nargin >= 2 && ~isempty(refName)
    [~, baseName] = fileparts(refName);
    baseName = regexprep(baseName, '\.nii$', '');

    sesTok  = regexp(baseName, '(?<=_ses-)[^_]+',  'match', 'once');
    taskTok = regexp(baseName, '(?<=_task-)[^_]+', 'match', 'once');
    acqTok  = regexp(baseName, '(?<=_acq-)[^_]+',  'match', 'once');
    dirTok  = regexp(baseName, '(?<=_dir-)[^_]+',  'match', 'once');
    runTok  = regexp(baseName, '(?<=_run-)[^_]+',  'match', 'once');

    if ~isempty(sesTok)
        prefixParts{end+1} = ['ses-', sesTok];
        keyParts{end+1} = sesTok;
    end
    if ~isempty(taskTok)
        prefixParts{end+1} = ['task-', taskTok];
        keyParts{end+1} = taskTok;
    end
    if ~isempty(acqTok) && (includeAcqDir || ~ismember(lower(acqTok), {'ax', 'cor', 'sag', 'iso'}))
        prefixParts{end+1} = ['acq-', acqTok];
        keyParts{end+1} = acqTok;
    end
    if includeAcqDir && ~isempty(dirTok)
        prefixParts{end+1} = ['dir-', dirTok];
        keyParts{end+1} = dirTok;
    end
    if ~isempty(runTok)
        prefixParts{end+1} = ['run-', runTok];
        keyParts{end+1} = runTok;
    end
end

prefix = [strjoin(prefixParts, '_'), '_'];
if isempty(keyParts)
    funcKey = 'default';
else
    funcKey = matlab.lang.makeValidName(strjoin(keyParts, '_'));
end
