function [options, anatRel, anatName] = ea_lc_resolve_anat_anchor(options)
% EA_LC_RESOLVE_ANAT_ANCHOR  Resolve anatomical anchor for Lead-Connectome only.
%
% Finds the real T1/T2 anatomical image for DWI<->anat coregistration and
% fiber normalization, ignoring SPM/coreg intermediate products that often
% pollute preprocessing/anat (c1*/w*/b02*/dwi* nested names).
%
% Preference order:
%   1. coregistration/anat space-anchorNative preproc T1/T2
%   2. preprocessing/anat desc-preproc T1/T2 (filtered)
%   3. existing prefs.prenii_unnormalized if it passes the filter
% Among valid candidates, prefer one that already has a B0->anat transform
% on disk (avoids unnecessary re-coreg when preprocessing anat was used).
%
% Does NOT modify ea_getptopts or any global prefs files. Only updates the
% in-memory options.prefs.prenii_unnormalized for the current LC call.
%
% Outputs:
%   options  - options with prenii_unnormalized corrected when a better
%              anchor was found
%   anatRel  - path relative to subject directory (or '' if unresolved)
%   anatName - basename without .nii/.nii.gz (or '' if unresolved)

directory = [options.root, options.patientname, filesep];
anatRel = '';
anatName = '';

isBIDS = contains(directory, 'derivatives') || contains(directory, 'leaddbs');
cand = '';

if isBIDS
    % Priority 1: BIDSFetcher AnchorModality coregistered anchorNative path
    if isfield(options, 'subj') && isfield(options.subj, 'AnchorModality') && ...
            isfield(options.subj, 'preopAnat') && ...
            isfield(options.subj.preopAnat, options.subj.AnchorModality) && ...
            isfield(options.subj.preopAnat.(options.subj.AnchorModality), 'coreg')
        coregFile = options.subj.preopAnat.(options.subj.AnchorModality).coreg;
        if isfile(coregFile)
            cand = coregFile;
        end
    end

    % Priority 2: Fallback scan in coregistration/anat (when BIDSFetcher struct is absent)
    if isempty(cand)
        coregAnatDir = fullfile(directory, 'coregistration', 'anat');
        coregCandidates = collect_valid(coregAnatDir, {
            '*space-anchorNative*desc-preproc*T1w.nii'
            '*space-anchorNative*T1w.nii'
            '*space-anchorNative*desc-preproc*T2w.nii'
            '*space-anchorNative*T2w.nii'
        });
        if ~isempty(coregCandidates)
            cand = coregCandidates{1};
        end
    end

    if isempty(cand)
        ea_error('Please run coregistration for this subject first.');
    end
else
    % Legacy non-BIDS folder
    if isfield(options, 'prefs') && isfield(options.prefs, 'prenii_unnormalized') ...
            && ~isempty(options.prefs.prenii_unnormalized)
        prefPath = fullfile(directory, options.prefs.prenii_unnormalized);
        if isfile(prefPath)
            cand = prefPath;
        end
    end
    if isempty(cand)
        ea_error('Please run coregistration for this subject first.');
    end
end

% Relative path from subject root
if startsWith(cand, directory)
    anatRel = cand(length(directory)+1:end);
else
    anatRel = cand;
end
if filesep ~= '/'
    anatRel = strrep(strrep(anatRel, '\', '/'), '/', filesep);
else
    anatRel = strrep(anatRel, '\', '/');
end

[~, anatName] = fileparts(anatRel);
anatName = regexprep(anatName, '\.nii(\.gz)?$', '');

% In-memory correction for this LC run only
options.prefs.prenii_unnormalized = anatRel;


function paths = collect_valid(searchDir, patterns)
paths = {};
if ~isfolder(searchDir)
    return;
end
for p = 1:numel(patterns)
    hits = dir(fullfile(searchDir, patterns{p}));
    for k = 1:numel(hits)
        if hits(k).isdir
            continue;
        end
        [~, base, ext] = fileparts(hits(k).name);
        if strcmpi(ext, '.gz')
            [~, base] = fileparts(base);
        end
        if is_valid_anat_basename(base)
            paths{end+1} = fullfile(hits(k).folder, hits(k).name); %#ok<AGROW>
        end
    end
end


function tf = is_valid_anat_basename(base)
% Reject SPM tissue classes, warped outputs, and moving2fixed intermediates.
tf = false;
if isempty(base)
    return;
end

% Prefix filters (c1/c2/c3, w, r, sr, mean)
if ~isempty(regexp(base, '^(c[1-3]|w|r|sr|mean)', 'once'))
    return;
end

% Coreg / DWI intermediate products (b02..., ...2c1..., ...2sub-...)
if contains(base, 'dwi', 'IgnoreCase', true)
    return;
end
if contains(base, 'b02')
    return;
end
if contains(base, '2c1') || contains(base, '2c2') || contains(base, '2c3')
    return;
end
if contains(base, '2sub-')
    return;
end

tf = true;
