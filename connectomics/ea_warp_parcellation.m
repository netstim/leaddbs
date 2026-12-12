function warpedParc = ea_warp_parcellation(reference, options)
% Warp a standard-space parcellation into anchor-native space and then into
% the target modality space (DWI b0 or fMRI rest), returning the path of the
% target-space parcellation NIfTI.

directory = [options.root, options.patientname, filesep];
overwrite = isfield(options, 'overwriteapproved') && options.overwriteapproved;
isBIDS = isfield(options, 'subj') && isfield(options.subj, 'subjId') && ~isempty(options.subj.subjId);

% Identify target modality (fMRI vs DWI)
rest_r = '';
if isfield(options, 'prefs') && isfield(options.prefs, 'rest') && ~isempty(options.prefs.rest)
    rest_r = ea_prependFilename(options.prefs.rest, 'r');
end
isFMRI = ~isempty(rest_r) && strcmp(reference, rest_r);
isDWI  = ~isFMRI && contains(reference, 'b0');

if isFMRI
    rest_hdmean = ea_prependFilename(options.prefs.rest, 'hdmean');
    reference = rest_hdmean;
    if ~isfile(fullfile(directory, reference))
        rest_mean = ea_prependFilename(options.prefs.rest, 'mean');
        if ~isfile(fullfile(directory, rest_mean))
            ea_meanimage(fullfile(directory, rest_r), rest_mean);
        end
        ea_reslice_nii(fullfile(directory, rest_mean), fullfile(directory, reference), [0.7, 0.7, 0.7], 0, 0, 1, [], [], 3);
    end
end

% Resolve output paths
parcName = options.lc.general.parcellation;
mniParc  = [ea_space(options, 'labeling'), parcName, '.nii'];

if isBIDS
    parcDir = fullfile(directory, 'connectomics', parcName);
    ea_mkdir(parcDir);
    anchorParc = fullfile(parcDir, ['sub-', options.subj.subjId, '_space-anchorNative_dseg.nii']);
    if isDWI
        sesPrefix  = ea_getdwiprefix(options.subj.subjId, reference);
        warpedParc = fullfile(parcDir, [sesPrefix, 'space-DWI_dseg.nii']);
        checkPng   = fullfile(parcDir, [sesPrefix, 'space-DWI_dseg.png']);
    elseif isFMRI
        fmriPrefix = resolve_fmri_prefix(options.subj.subjId, options.prefs.rest);
        warpedParc = fullfile(parcDir, [fmriPrefix, 'space-BOLD_dseg.nii']);
        checkPng   = fullfile(parcDir, [fmriPrefix, 'space-BOLD_dseg.png']);
    else
        [~, refBase] = fileparts(reference);
        warpedParc = fullfile(parcDir, ['sub-', options.subj.subjId, '_space-', refBase, '_dseg.nii']);
        checkPng   = fullfile(parcDir, ['sub-', options.subj.subjId, '_space-', refBase, '_dseg.png']);
    end
else
    parcDir = fullfile(directory, 'templates', 'labeling');
    ea_mkdir(parcDir);
    anchorParc = fullfile(parcDir, ['w', parcName, '.nii']);
    if isDWI
        refShort = 'b0';
    elseif isFMRI
        refShort = 'rest';
    else
        [~, refShort] = fileparts(reference);
    end
    warpedParc = fullfile(parcDir, [refShort, 'w', parcName, '.nii']);
    checkPng   = fullfile(directory, 'checkreg', [parcName, '2', refShort, '.png']);
end

% Step 1: Warp MNI parcellation -> anchor-native space
if ~isfile(anchorParc) || overwrite
    if isBIDS
        if ~isfield(options.subj, 'norm') || ~isfield(options.subj.norm, 'log') || ...
                ~isfile(options.subj.norm.log.method)
            ea_error('Normalization not found. Please run normalization for this subject first.');
        end
        normJson = loadjson(options.subj.norm.log.method);
        if contains(normJson.method, 'FNIRT')
            useinterp = 'nn';
        else
            parc = ea_load_nii(mniParc);
            if numel(unique(parc.img(:))) > 500
                useinterp = 'NearestNeighbor';
            else
                useinterp = 'GenericLabel';
            end
        end
        ea_apply_normalization_tofile(options, {mniParc}, {anchorParc}, 1, useinterp);
    else
        whichnormmethod = ea_whichnormmethod(directory);
        switch whichnormmethod
            case ea_getantsnormfuns
                useinterp = 'GenericLabel';
                parc = ea_load_nii(mniParc);
                if numel(unique(parc.img(:))) > 500
                    useinterp = 'NearestNeighbor';
                end
                ea_ants_apply_transforms(options, {mniParc}, {anchorParc}, 1, '', '', useinterp);
            case ea_getfslnormfuns
                ea_fsl_apply_normalization(options, {mniParc}, {anchorParc}, 1, '', '', 'nn');
            otherwise
                normFile = fullfile(ea_connectome_normparams_dir(directory), 'y_ea_inv_normparams.nii');
                if ~isfile(normFile)
                    ea_error('Normalization not found. Please run normalization for this subject first.');
                end
                matlabbatch{1}.spm.util.defs.comp{1}.def = {normFile};
                matlabbatch{1}.spm.util.defs.out{1}.pull.fnames = {mniParc};
                matlabbatch{1}.spm.util.defs.out{1}.pull.savedir.saveusr = {parcDir};
                matlabbatch{1}.spm.util.defs.out{1}.pull.interp = 0;
                matlabbatch{1}.spm.util.defs.out{1}.pull.mask = 1;
                matlabbatch{1}.spm.util.defs.out{1}.pull.fwhm = [0 0 0];
                spm_jobman('run', {matlabbatch});
                clear matlabbatch
        end
    end
end

% Step 2: Resample anchor-native parcellation -> target modality space
if ~isfile(warpedParc) || overwrite
    refFile = fullfile(directory, reference);
    if isBIDS && isDWI
        [invTransform, method] = find_anchor_to_dwi_transform(directory, options, refFile);
        if isempty(invTransform)
            ea_error(['Coregistration transformation between anatomical anchor and b0 not found', ...
                      ' (method: "%s"). Please run coregistration for this subject first.'], method);
        end
        if endsWith(invTransform, '.nii.gz')
            ea_ants_apply_transforms(struct, anchorParc, warpedParc, 0, refFile, invTransform, 'NearestNeighbor');
        else
            ea_apply_coregistration(refFile, anchorParc, warpedParc, invTransform, 'label');
        end
    else
        % fMRI or Classic fallback
        [~, anatfname] = fileparts(options.prefs.prenii_unnormalized);
        if isFMRI
            refShort = 'rest';
        else
            [~, refShort] = fileparts(reference);
        end
        coregLogFile = fullfile(directory, 'coregistration', 'log', 'ea_coregmrmethod_applied.mat');
        if ~isfile(coregLogFile)
            coregLogFile = fullfile(directory, 'ea_coregmrmethod_applied.mat');
        end
        if isfile(coregLogFile)
            coregmrmethod = load(coregLogFile);
            images = fieldnames(coregmrmethod);
            if any(contains(images, refShort))
                options.coregmr.method = coregmrmethod.(images{contains(images, refShort)});
            end
        end
        options.coregmr.method = strrep(options.coregmr.method, 'Hybrid SPM & ', '');
        if strcmp(options.coregmr.method, 'ANTsSyN')
            pattern = [refShort, '2', anatfname, 'InverseComposite\.nii\.gz$'];
        else
            pattern = [anatfname, '2', refShort, '_', lower(options.coregmr.method), '\d*\.(mat|h5)$'];
        end
        transform = ea_regexpdir(directory, pattern, 0);
        if isempty(transform) || overwrite
            [~, anatBaseName] = fileparts(ea_stripext(options.prefs.prenii_unnormalized));
            outputName = [refShort, '_', anatBaseName, '.nii'];
            if contains(reference, filesep)
                [refDir, ~] = fileparts(reference);
                outputPath = fullfile(refDir, outputName);
            else
                outputPath = outputName;
            end
            if strcmp(options.coregmr.method, 'ANTsSyN')
                ea_ants_nonlinear_coreg(fullfile(directory, options.prefs.prenii_unnormalized), ...
                    refFile, fullfile(directory, outputPath));
                ea_delete(fullfile(directory, outputPath));
                transform = fullfile(directory, [refShort, '2', anatBaseName, 'InverseComposite.nii.gz']);
            else
                transform = ea_coregimages(options, fullfile(directory, options.prefs.prenii_unnormalized), ...
                    refFile, fullfile(directory, outputPath), [], 1, [], 1);
                if strcmp(reference, ['mean', options.prefs.rest])
                    cellfun(@(f) movefile(f, strrep(f, 'mean', 'r')), transform);
                    transform = strrep(transform, 'mean', 'r');
                end
                transform = transform{1};
            end
        else
            transform = transform{end};
        end
        if strcmp(options.coregmr.method, 'ANTsSyN')
            ea_ants_apply_transforms(struct, anchorParc, warpedParc, 0, refFile, transform, 'NearestNeighbor');
        else
            ea_apply_coregistration(refFile, anchorParc, warpedParc, transform, 'label');
        end
    end

    ea_mkdir(fileparts(checkPng));
    ea_gencheckregpair(warpedParc, refFile, checkPng);
end


function prefix = resolve_fmri_prefix(subjId, restPath)
prefix = ['sub-', subjId, '_'];
if ~isempty(restPath)
    sesTok  = regexp(restPath, '(?<=_ses-)[^_/\\]+', 'match', 'once');
    taskTok = regexp(restPath, '(?<=_task-)[^_/\\]+', 'match', 'once');
    runTok  = regexp(restPath, '(?<=_run-)[^_/\\]+', 'match', 'once');
    if ~isempty(sesTok),  prefix = [prefix, 'ses-', sesTok, '_']; end
    if ~isempty(taskTok), prefix = [prefix, 'task-', taskTok, '_']; end
    if ~isempty(runTok),  prefix = [prefix, 'run-', runTok, '_']; end
end


function [hit, method] = find_anchor_to_dwi_transform(directory, options, b0File)
hit = '';
method = '';
b0Mod = ea_getmodality(b0File);

if isfield(options, 'subj') && isfield(options.subj, 'coreg') && ...
        isfield(options.subj.coreg, 'log') && isfile(options.subj.coreg.log.method)
    try
        j = loadjson(options.subj.coreg.log.method);
        if isfield(j, 'method')
            if isfield(j.method, b0Mod)
                method = j.method.(b0Mod);
            elseif isfield(j.method, 'b0')
                method = j.method.b0;
            end
        end
    catch
    end
end
if isempty(method) && isfield(options, 'coregmr') && isfield(options.coregmr, 'method')
    method = options.coregmr.method;
end

suffix = method_to_suffix(method);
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
        legacyCandidate = regexprep(candidate, '_ses-[^_]+(?=_from-)', '');
        if ~strcmp(legacyCandidate, candidate) && isfile(legacyCandidate)
            hit = legacyCandidate;
            return;
        end
    end
end

xfmDir = fullfile(directory, 'coregistration', 'transformations');
if isfolder(xfmDir)
    sesPrefix = ea_getdwiprefix(options.subj.subjId, b0File);
    if ~isempty(suffix)
        d = dir(fullfile(xfmDir, [sesPrefix, 'from-anchorNative_to-DWI_desc-', suffix]));
        if ~isempty(d)
            hit = fullfile(d(end).folder, d(end).name);
            return;
        end
    end
    d = dir(fullfile(xfmDir, [sesPrefix, 'from-anchorNative_to-DWI_desc-*.mat']));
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
