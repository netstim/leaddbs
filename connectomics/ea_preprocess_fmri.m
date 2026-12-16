function options = ea_preprocess_fmri(options)

directory = [options.root, options.patientname, filesep];
overwrite = isfield(options, 'overwriteapproved') && options.overwriteapproved;
isBIDS = isfield(options, 'subj') && isfield(options.subj, 'subjId') && ~isempty(options.subj.subjId) && ...
    isfield(options.subj, 'preproc') && isfield(options.subj.preproc, 'func') && ...
    isfield(options.subj, 'activeFuncKey') && isfield(options.subj.preproc.func, options.subj.activeFuncKey);

%% 1. Realign fMRI (generates desc-realigned_bold, boldref, desc-confounds_motion)
options = ea_realign_fmri(options);

%% 2. Ensure BOLD <-> anchorNative coregistration & tissue masks in BOLD space
if isBIDS
    options = ea_ensure_fmri_coreg(options);
    anatMasks = ea_ensure_anat_tissue_masks(options, directory);
    ea_resample_masks_to_bold(options, directory, anatMasks, overwrite);
else
    ea_preprocess_fmri_classic_masks(options, directory);
end

%% 3. Smooth realigned fMRI
ea_smooth_fmri(options, directory, isBIDS, overwrite);


function anatMasks = ea_ensure_anat_tissue_masks(options, directory)
% Ensure GM/WM/CSF tissue probability masks exist in anchorNative space under
% coregistration/anat/sub-<id>_ses-preop_space-anchorNative_label-{GM,WM,CSF}_mask.nii.
% Shared across all fMRI runs (runs SPM12 Segment at most once per subject).

coregAnatDir = fullfile(directory, 'coregistration', 'anat');
ea_mkdir(coregAnatDir);
basePrefix = fullfile(coregAnatDir, ['sub-', options.subj.subjId, '_ses-preop_space-anchorNative_label-']);
anatMasks = { ...
    [basePrefix, 'GM_mask.nii'], ...
    [basePrefix, 'WM_mask.nii'], ...
    [basePrefix, 'CSF_mask.nii']};

if all(cellfun(@isfile, anatMasks))
    disp('Anatomical GM/WM/CSF masks already exist, skipping segmentation.');
    return;
end

anchorFile = '';
if isfield(options.subj, 'coreg') && isfield(options.subj.coreg, 'anat') && ...
        isfield(options.subj.coreg.anat, 'preop') && isfield(options.subj, 'AnchorModality') && ...
        isfield(options.subj.coreg.anat.preop, options.subj.AnchorModality)
    anchorFile = options.subj.coreg.anat.preop.(options.subj.AnchorModality);
end
if isempty(anchorFile) || ~isfile(anchorFile)
    anchorFile = fullfile(directory, options.prefs.prenii_unnormalized);
end

disp('Running SPM12 segmentation on anatomical anchor for GM/WM/CSF masks...');
matlabbatch{1}.spm.spatial.preproc.channel.vols = {[anchorFile, ',1']};
matlabbatch{1}.spm.spatial.preproc.channel.biasreg = 0.001;
matlabbatch{1}.spm.spatial.preproc.channel.biasfwhm = 60;
matlabbatch{1}.spm.spatial.preproc.channel.write = [0 0];

for ti = 1:3
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).tpm = {[spm('Dir'), '/tpm/TPM.nii,', num2str(ti)]};
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).ngaus = ti;
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).native = [1 0];
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).warped = [0 0];
end
for ti = 4:6
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).tpm = {[spm('Dir'), '/tpm/TPM.nii,', num2str(ti)]};
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).ngaus = 2;
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).native = [0 0];
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).warped = [0 0];
end

matlabbatch{1}.spm.spatial.preproc.warp.mrf = 1;
matlabbatch{1}.spm.spatial.preproc.warp.cleanup = 1;
matlabbatch{1}.spm.spatial.preproc.warp.reg = [0 0.001 0.5 0.05 0.2];
matlabbatch{1}.spm.spatial.preproc.warp.affreg = 'mni';
matlabbatch{1}.spm.spatial.preproc.warp.fwhm = 0;
matlabbatch{1}.spm.spatial.preproc.warp.samp = 3;
matlabbatch{1}.spm.spatial.preproc.warp.write = [0 0];

spm_jobman('run', {matlabbatch});
clear matlabbatch

[aDir, aName] = fileparts(anchorFile);
for ti = 1:3
    srcMask = fullfile(aDir, ['c', num2str(ti), aName, '.nii']);
    if isfile(srcMask)
        movefile(srcMask, anatMasks{ti}, 'f');
    end
end
ea_delete(fullfile(aDir, [aName, '_seg8.mat']));
disp('Done.');


function ea_resample_masks_to_bold(options, directory, anatMasks, overwrite)
fKey = options.subj.activeFuncKey;
fp = options.subj.preproc.func.(fKey);
boldMasks = {fp.gmMask, fp.wmMask, fp.csfMask};

if ~overwrite && all(cellfun(@isfile, boldMasks))
    return;
end

invTransform = find_anchor_to_bold_transform(options, directory, fp);
if isempty(invTransform)
    ea_error('Coregistration transformation between anatomical anchor and BOLD (%s) not found. Please run coregistration first.', fKey);
end

for ti = 1:3
    ea_apply_coregistration(fp.boldref, anatMasks{ti}, boldMasks{ti}, invTransform, 'linear');
end


function hit = find_anchor_to_bold_transform(options, directory, fp)
hit = '';
modBoldref = ea_getmodality(fp.boldref);
method = '';

if isfield(options.subj, 'coreg') && isfield(options.subj.coreg, 'log') && ...
        isfile(options.subj.coreg.log.method)
    try
        j = loadjson(options.subj.coreg.log.method);
        if isfield(j, 'method') && isfield(j.method, modBoldref)
            method = j.method.(modBoldref);
        end
    catch
    end
end
if isempty(method) && isfield(options, 'coregmr') && isfield(options.coregmr, 'method')
    method = options.coregmr.method;
end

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

if ~isempty(suffix) && isfield(options.subj.coreg, 'transform') && ...
        isfield(options.subj.coreg.transform, modBoldref)
    cand = [options.subj.coreg.transform.(modBoldref).inverseBaseName, suffix];
    if isfile(cand)
        hit = cand;
        return;
    end
end

xfmDir = fullfile(directory, 'coregistration', 'transformations');
if isfolder(xfmDir)
    if ~isempty(suffix)
        d = dir(fullfile(xfmDir, [fp.prefix, 'from-anchorNative_to-BOLD_desc-', suffix]));
        if ~isempty(d)
            hit = fullfile(d(end).folder, d(end).name);
            return;
        end
    end
    d = dir(fullfile(xfmDir, [fp.prefix, 'from-anchorNative_to-BOLD_desc-*.mat']));
    d = d(~endsWith({d.name}, '44.mat'));
    if ~isempty(d)
        hit = fullfile(d(end).folder, d(end).name);
        return;
    end
end


function ea_smooth_fmri(options, directory, isBIDS, overwrite)
if isBIDS
    fKey = options.subj.activeFuncKey;
    fp = options.subj.preproc.func.(fKey);
    realignedFile = fp.realigned;
    smoothedFile  = fp.smoothed;
else
    realignedFile = fullfile(directory, ea_prependFilename(options.prefs.rest, 'r'));
    smoothedFile  = fullfile(directory, ea_prependFilename(options.prefs.rest, 'sr'));
end

if ~overwrite && isfile(smoothedFile)
    return;
end

V = spm_vol(realignedFile);
signallength = length(V);
filetimepts = ea_appendVolNum(realignedFile, 1:signallength);

matlabbatch{1}.spm.spatial.smooth.data = filetimepts;
matlabbatch{1}.spm.spatial.smooth.fwhm = [6 6 6];
matlabbatch{1}.spm.spatial.smooth.dtype = 0;
matlabbatch{1}.spm.spatial.smooth.im = 0;
matlabbatch{1}.spm.spatial.smooth.prefix = 's';
spm_jobman('run', {matlabbatch});
clear matlabbatch

[rDir, rName, rExt] = fileparts(realignedFile);
spmSmoothed = fullfile(rDir, ['s', rName, rExt]);
if isfile(spmSmoothed) && ~strcmp(spmSmoothed, smoothedFile)
    movefile(spmSmoothed, smoothedFile, 'f');
end


function ea_preprocess_fmri_classic_masks(options, directory)
% Legacy non-BIDS fallback for tissue segmentation and coregistration
[anatDir, anatName] = fileparts(fullfile(directory, options.prefs.prenii_unnormalized));
c1File = fullfile(anatDir, ['c1', anatName, '.nii']);
c2File = fullfile(anatDir, ['c2', anatName, '.nii']);
c3File = fullfile(anatDir, ['c3', anatName, '.nii']);

if ~isfile(c1File) || ~isfile(c2File) || ~isfile(c3File)
    disp('Running SPM12 segmentation for anat...');
    anatFile = fullfile(directory, options.prefs.prenii_unnormalized);
    matlabbatch{1}.spm.spatial.preproc.channel.vols = {[anatFile, ',1']};
    matlabbatch{1}.spm.spatial.preproc.channel.biasreg = 0.001;
    matlabbatch{1}.spm.spatial.preproc.channel.biasfwhm = 60;
    matlabbatch{1}.spm.spatial.preproc.channel.write = [0 0];
    for ti = 1:3
        matlabbatch{1}.spm.spatial.preproc.tissue(ti).tpm = {[spm('Dir'), '/tpm/TPM.nii,', num2str(ti)]};
        matlabbatch{1}.spm.spatial.preproc.tissue(ti).ngaus = ti;
        matlabbatch{1}.spm.spatial.preproc.tissue(ti).native = [1 0];
        matlabbatch{1}.spm.spatial.preproc.tissue(ti).warped = [0 0];
    end
    for ti = 4:6
        matlabbatch{1}.spm.spatial.preproc.tissue(ti).tpm = {[spm('Dir'), '/tpm/TPM.nii,', num2str(ti)]};
        matlabbatch{1}.spm.spatial.preproc.tissue(ti).ngaus = 2;
        matlabbatch{1}.spm.spatial.preproc.tissue(ti).native = [0 0];
        matlabbatch{1}.spm.spatial.preproc.tissue(ti).warped = [0 0];
    end
    matlabbatch{1}.spm.spatial.preproc.warp.mrf = 1;
    matlabbatch{1}.spm.spatial.preproc.warp.cleanup = 1;
    matlabbatch{1}.spm.spatial.preproc.warp.reg = [0 0.001 0.5 0.05 0.2];
    matlabbatch{1}.spm.spatial.preproc.warp.affreg = 'mni';
    matlabbatch{1}.spm.spatial.preproc.warp.fwhm = 0;
    matlabbatch{1}.spm.spatial.preproc.warp.samp = 3;
    matlabbatch{1}.spm.spatial.preproc.warp.write = [0 0];
    spm_jobman('run', {matlabbatch});
    clear matlabbatch
end

coregmethod = strrep(options.coregmr.method, 'Hybrid SPM & ', '');
options.coregmr.method = coregmethod;
rest_r = ea_prependFilename(options.prefs.rest, 'r');
rest_mean = ea_prependFilename(options.prefs.rest, 'mean');
if ~isfile(fullfile(directory, rest_mean))
    ea_meanimage(fullfile(directory, rest_r), rest_mean);
end
[~, anatBaseName] = ea_niifileparts(options.prefs.prenii_unnormalized);
rest_r_noext = ea_stripext(rest_r);
rest_r_anat = ea_prependFilename(rest_r_noext, '', ['_', anatBaseName, '.nii']);
transform = ea_coregimages(options, fullfile(directory, options.prefs.prenii_unnormalized), ...
    fullfile(directory, rest_mean), fullfile(directory, rest_r_anat), [], 1, [], 1);
transform = transform{1};
for i = 1:3
    anat_c = ea_prependFilename(options.prefs.prenii_unnormalized, ['c', num2str(i)]);
    rest_r_c_anat = ea_prependFilename(rest_r_noext, '', ['_c', num2str(i), anatBaseName, '.nii']);
    ea_apply_coregistration(fullfile(directory, rest_mean), fullfile(directory, anat_c), ...
        fullfile(directory, rest_r_c_anat), transform, 'linear');
end
