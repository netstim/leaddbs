function maskPath = ea_gentrackingmask(options, threshold)
% Generate brain mask in DWI (b0) space from the coregistered native
% anatomical anchor using the existing anchorNative -> DWI transform.

if nargin < 2
    threshold = 1;
end

directory = [options.root, options.patientname, filesep];
maskDir = fullfile(directory, 'preprocessing', 'dwi');
if ~isfolder(maskDir)
    mkdir(maskDir);
end

anatFile = fullfile(directory, options.prefs.prenii_unnormalized);
if ~isfile(anatFile)
    ea_error('Please run coregistration for this subject first.');
end

b0File = fullfile(directory, options.prefs.b0);
if ~isfile(b0File)
    ea_error('B0 image not found (%s). Please run coregistration for this subject first.', b0File);
end

% Resolve target DWI-space brain mask path
maskPath = resolve_dwi_mask_path(directory, options);

% 1. Generate BIDS-compliant anatomical brain mask via ea_genbrainmask
[anatDir, anatName] = fileparts(anatFile);
if isBIDSFileName(anatFile)
    parsed = parseBIDSFilePath(anatFile);
    anatBrainMask = setBIDSEntity(anatFile, 'mod', parsed.suffix, 'label', 'Brain', 'suffix', 'mask');
else
    anatBrainMask = fullfile(anatDir, [anatName, '_brainmask.nii']);
end

overwrite = isfield(options, 'overwriteapproved') && options.overwriteapproved;
if ~isfile(anatBrainMask) || overwrite
    fprintf('Generating brain mask from native anatomical image...\n');
    ea_genbrainmask(anatFile);
    % Remove SPM segmentation sidecar
    ea_delete(fullfile(anatDir, [anatName, '_seg8.mat']));
    fprintf('Brain mask generated successfully.\n');
else
    fprintf('Anatomical brain mask already exists, reusing: %s\n', anatBrainMask);
end

% 2. Find existing anchorNative -> DWI inverse transform
[invTransform, method] = find_anchor_to_dwi_transform(directory, options);
if isempty(invTransform)
    ea_error(['Coregistration transformation between anatomical anchor and b0 not found', ...
              ' (method: "%s"). Please run coregistration for this subject first.'], method);
end
fprintf('Using anchor -> DWI transform: %s\n', invTransform);

% 3. Warp anatomical brain mask to DWI (b0) space and threshold in memory
tmpMask = fullfile(maskDir, ['tmp_', char(java.util.UUID.randomUUID), '_mask.nii']);
cleanupObj = onCleanup(@() ea_delete(tmpMask));

if endsWith(invTransform, '.nii.gz')
    ea_ants_apply_transforms(struct, anatBrainMask, tmpMask, 0, b0File, invTransform, 'Linear');
else
    ea_apply_coregistration(b0File, anatBrainMask, tmpMask, invTransform, 'ln');
end

tr = ea_load_nii(tmpMask);
if threshold
    tr.img = uint8(tr.img > 0.1);
    tr.dt = [2 0]; % uint8
    tr.pinfo(1:2) = [1, 0];
end
tr.fname = maskPath;
tr.descrip = 'DWI Brain Tracking Mask';
ea_write_nii(tr);


function maskPath = resolve_dwi_mask_path(directory, options)
if isfield(options, 'prefs') && isfield(options.prefs, 'trackingmask') && ~isempty(options.prefs.trackingmask)
    maskPath = fullfile(directory, options.prefs.trackingmask);
    return;
end

[~, b0Name] = fileparts(options.prefs.b0);
if isfield(options, 'subj') && isfield(options.subj, 'subjId') && ~isempty(options.subj.subjId)
    subjId = options.subj.subjId;
else
    subjId = options.patientname;
end
sesPrefix = ea_getdwiprefix(subjId, b0Name);
maskPath = fullfile(directory, 'preprocessing', 'dwi', [sesPrefix, 'space-DWI_label-Brain_mask.nii']);


function [hit, method] = find_anchor_to_dwi_transform(directory, options)
hit = '';
method = '';
b0Mod = ea_getmodality(options.prefs.b0);

% 1. Read method actually used for this session's B0 from BIDS coregistration log
coregLogFile = '';
if isfield(options, 'subj') && isfield(options.subj, 'coreg') && ...
        isfield(options.subj.coreg, 'log') && isfield(options.subj.coreg.log, 'method')
    coregLogFile = options.subj.coreg.log.method;
elseif isfield(options, 'subj') && isfield(options.subj, 'subjId')
    coregLogFile = fullfile(directory, 'coregistration', 'log', ...
        ['sub-', options.subj.subjId, '_desc-coregmethod.json']);
end

if ~isempty(coregLogFile) && isfile(coregLogFile)
    try
        json = loadjson(coregLogFile);
        if isfield(json, 'method')
            if isfield(json.method, b0Mod)
                method = json.method.(b0Mod);
            elseif strcmpi(b0Mod, 'preop_b0') && isfield(json.method, 'b0')
                method = json.method.b0;
            end
        end
    catch
    end
end
if isempty(method) && isfield(options, 'coregmr') && isfield(options.coregmr, 'method')
    method = options.coregmr.method;
end

suffix = method_to_suffix(method);

% 2. Primary: standard BIDS transform in coregistration/transformations/
if ~isempty(suffix) && isfield(options, 'subj') && isfield(options.subj, 'coreg') && ...
        isfield(options.subj.coreg, 'transform')
    invBase = '';
    if isfield(options.subj.coreg.transform, b0Mod)
        invBase = options.subj.coreg.transform.(b0Mod).inverseBaseName;
    elseif isfield(options.subj.coreg.transform, 'b0')
        invBase = options.subj.coreg.transform.b0.inverseBaseName;
    end
    if ~isempty(invBase)
        candidate = [invBase, suffix];
        if isfile(candidate)
            hit = candidate;
            return;
        end
        % Fallback for pre-session-tagged BIDS transform
        legacyCandidate = regexprep(candidate, '_ses-[^_]+(?=_from-)', '');
        if ~strcmp(legacyCandidate, candidate) && isfile(legacyCandidate)
            hit = legacyCandidate;
            return;
        end
    end
end

% 3. Secondary: scan coregistration/transformations/ for from-anchorNative_to-DWI
xfmDir = fullfile(directory, 'coregistration', 'transformations');
if isfolder(xfmDir)
    if ~isempty(suffix)
        d = dir(fullfile(xfmDir, ['*_from-anchorNative_to-DWI_desc-', suffix]));
        if ~isempty(d)
            hit = fullfile(d(end).folder, d(end).name);
            return;
        end
    end
    % Any non-44 inverse transform as last resort
    d = dir(fullfile(xfmDir, '*_from-anchorNative_to-DWI_desc-*.mat'));
    d = d(~endsWith({d.name}, '44.mat'));
    if ~isempty(d)
        hit = fullfile(d(end).folder, d(end).name);
        return;
    end
end


function suffix = method_to_suffix(method)
switch lower(strtrim(method))
    case lower({'ANTs (Avants 2008)', 'ANTs'})
        suffix = 'ants.mat';
    case lower({'FLIRT (Jenkinson 2001 & 2002)', 'FLIRT'})
        suffix = 'flirt.mat';
    case lower({'SPM (Friston 2007)', 'SPM'})
        suffix = 'spm.mat';
    case lower({'BRAINSFit (Johnson 2007)', 'BRAINSFit'})
        suffix = 'brainsfit.mat';
    otherwise
        suffix = '';
end
