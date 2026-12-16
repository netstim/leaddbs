function [restPath, funcKey, connLabel, seedTag, patOpts] = ea_resolve_patient_fmri(subjDir, connectome, options)
% Resolve patient-specific fMRI BOLD path, funcKey, BIDS connLabel, and seedTag.
% Supports:
%   - 'Patient''s fMRI'                              (single/first run)
%   - 'Patient''s fMRI - <funcKey>'                  (e.g. 'postop6m_mem_dbson')
%   - 'Patient''s fMRI - <full BIDS or legacy name>' (backward compatibility)

if ~exist('options', 'var') || ~isstruct(options)
    options = struct();
end

subjDir = strip(char(subjDir), 'right', filesep);
patOpts = ea_getptopts(subjDir, options);

if strcmp(connectome, 'Patient''s fMRI')
    reqTag = '';
elseif startsWith(connectome, 'Patient''s fMRI - ')
    reqTag = strtrim(erase(connectome, 'Patient''s fMRI - '));
else
    reqTag = strtrim(connectome);
end

restPath = '';
funcKey = '';

if isfield(patOpts, 'subj') && isfield(patOpts.subj, 'preproc') && ...
        isfield(patOpts.subj.preproc, 'func') && isstruct(patOpts.subj.preproc.func)
    fKeys = fieldnames(patOpts.subj.preproc.func);
    for fk = 1:numel(fKeys)
        k = fKeys{fk};
        fn = patOpts.subj.preproc.func.(k);
        hasBold = isfield(fn, 'bold') && isfile(fn.bold);
        hasRaw = isfield(fn, 'rawBold') && isfile(fn.rawBold);
        if ~hasBold && ~hasRaw
            continue;
        end

        if isempty(reqTag)
            funcKey = k;
            break;
        end

        % Match funcKey directly, full basename, or BIDS entity suffix without sub-/bold
        candNames = {k};
        if isfield(fn, 'bold') && ~isempty(fn.bold)
            [~, bn] = fileparts(fn.bold);
            bn = regexprep(bn, '\.nii$', '');
            candNames{end+1} = bn;
            candNames{end+1} = regexprep(regexprep(bn, '^sub-[^_]+_', ''), '_bold$', '');
        end
        if isfield(fn, 'rawBold') && ~isempty(fn.rawBold)
            [~, rn] = fileparts(fn.rawBold);
            rn = regexprep(rn, '\.nii$', '');
            candNames{end+1} = rn;
            candNames{end+1} = regexprep(regexprep(rn, '^sub-[^_]+_', ''), '_bold$', '');
        end

        if any(strcmp(candNames, reqTag))
            funcKey = k;
            break;
        end
    end

    if ~isempty(funcKey)
        fn = patOpts.subj.preproc.func.(funcKey);
        if (~isfield(fn, 'bold') || ~isfile(fn.bold)) && isfield(fn, 'rawBold') && isfile(fn.rawBold)
            patOpts = ea_prepare_fmri_bids(patOpts);
            fn = patOpts.subj.preproc.func.(funcKey);
        end
        restPath = fn.bold;
    end
end

if isempty(restPath) && ~isempty(reqTag)
    restPath = fullfile(subjDir, [reqTag, '.nii']);
end

if isempty(reqTag)
    connLabel = 'patientFMRI';
    seedTag = 'fMRI';
else
    if ~isempty(funcKey)
        runSlug = to_camel_alnum(funcKey);
    else
        runSlug = to_camel_alnum(reqTag);
    end
    connLabel = ['patientFMRI', runSlug];
    seedTag = ['fMRI', runSlug];
end


function slug = to_camel_alnum(str)
parts = regexp(str, '[A-Za-z0-9]+', 'match');
if isempty(parts)
    slug = '';
    return;
end
for i = 2:numel(parts)
    parts{i}(1) = upper(parts{i}(1));
end
slug = strjoin(parts, '');
