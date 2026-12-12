function varargout = ea_normalize_ants(options)
% This is a function that normalizes both a copy of transversal and coronal
% images into MNI-space. The goal was to make the procedure both robust and
% automatic, but still, it must be said that normalization results should
% be taken with much care because all reconstruction results heavily depend
% on these results. Normalization of DBS-MR-images is especially
% problematic since usually, the field of view doesn't cover the whole
% brain (to reduce SAR-levels during acquisition) and since electrode
% artifacts can impair the normalization process. Therefore, normalization
% might be best archieved with other tools that have specialized on
% normalization of such image data.
%
% The procedure used here uses the ANTs Syn approach to map a patient's
% brain to MNI space directly
% __________________________________________________________________________________
% Copyright (C) 2015 Charite University Medicine Berlin, Movement Disorders Unit
% Andreas Horn


if ischar(options) % return name of method.
    varargout{1} = 'ANTs (Avants 2008)';
    varargout{2} = 1; % dummy output
    varargout{3} = 1; % hassettings.
    varargout{4} = 1; % is multispectral
    return
end

usefa = options.prefs.machine.normsettings.ants_usefa;

% Resolve coregistered FA path: prefer BIDS coregistration/dwi (preop first), fall back to coregistration/anat or prefs
fa2anatPath = '';
coregDwiDir = fullfile(options.subj.subjDir, 'coregistration', 'dwi');
faCoregFiles = dir(fullfile(coregDwiDir, '*_fa.nii'));
if isempty(faCoregFiles)
    coregAnatDir = fullfile(options.subj.subjDir, 'coregistration', 'anat');
    faCoregFiles = dir(fullfile(coregAnatDir, '*_fa.nii'));
end
faCoregFiles = faCoregFiles(~strncmp({faCoregFiles.name}, '._', 2));
if ~isempty(faCoregFiles)
    preopIdx = find(contains({faCoregFiles.name}, 'ses-preop', 'IgnoreCase', true), 1);
    if ~isempty(preopIdx)
        fa2anatPath = fullfile(faCoregFiles(preopIdx).folder, faCoregFiles(preopIdx).name);
    else
        fa2anatPath = fullfile(faCoregFiles(1).folder, faCoregFiles(1).name);
    end
elseif isfield(options.prefs, 'fa2anat') && ~isempty(options.prefs.fa2anat)
    fa2anatPath = fullfile(options.subj.subjDir, options.prefs.fa2anat);
end
usebrainmask=0;

cnt=1;
spacedef = options.bids.spacedef;

% Drop diffusion-derived modalities (b0 and fa) — no MNI templates exist for them
preopStruct = options.subj.coreg.anat.preop;
for fn = fieldnames(preopStruct)'
    if any(strcmp(fn{1}, {'b0', 'fa'}))
        preopStruct = rmfield(preopStruct, fn{1});
    end
end

if usefa && ~isempty(fa2anatPath) && isfile(fa2anatPath)
    faTemplate = fullfile(ea_space(options), 'fa.nii');

    if isfile(faTemplate)
        % Coregistered FA already exists — use it directly
        disp('Including FA information for white-matter normalization.'); 
        template{cnt} = faTemplate;
        moving{cnt}   = fa2anatPath;
        weights(cnt)  = 1.25;
        cnt = cnt + 1;

        % Always skull-strip when FA is used: FA noise outside the brain can bend
        % the brainstem. ANTs then uses the template brain mask (brainmask.nii.gz).
        % Applies to this run only; the checkbox in ANTs settings is unchanged.
        if ~options.prefs.machine.normsettings.ants_skullstripped
            disp('FA included: skull-stripping (template brain mask) switched on for this normalization.');
            options.prefs.machine.normsettings.ants_skullstripped = 1;
        end

        % 'fa' already added above — drop from generic loop to avoid double-add.
        if isfield(preopStruct, 'fa')
            preopStruct = rmfield(preopStruct, 'fa');
        end
    end
end

disp(['Pre-op ', strjoin(fieldnames(preopStruct), ', '), ' images included for normalization']);
imagePresent = flip(struct2cell(preopStruct)); % Flip the order so anchor will be the last one

% The convergence criterion for the multivariate scenario is a slave to the
% last metric you pass on the ANTs command line.
for i = 1:length(imagePresent)
    % Set template image
    template{cnt} = ea_matchTemplate(imagePresent{i}, spacedef);

    % Segment and mask image when needed.
    if usebrainmask
        moving{cnt} = ea_maskimg(imagePresent{i});
    else
        moving{cnt} = imagePresent{i};
    end

    % Set weights
    weights(cnt) = 1.25;
    cnt = cnt+1;
end

% Add segmentations in case present (under coregistration/segmentations)
segmentations = ea_regexpdir([options.subj.subjDir, filesep, 'segmentations'], '.*\.nii(\.gz)?$', 0);
if ~isempty(segmentations)
    for i=1:length(segmentations)
        [~, segName] = ea_niifileparts(segmentations{i});
        segTemplate = ea_regexpdir([ea_space, 'segmentations'], [segName, '\.nii(\.gz)?$'], 0);
        if ~isempty(segTemplate) % Found matching template in template space segmentations folder
            disp(['Including ', segName, ' segmentation for segment based assistance (weight = 20).']);
            moving = [segmentations{i}, moving]; % append to front (since last one is convergence critical)
            template = [segTemplate{1}, template];
            weights = [20, weights]; % set weight to 20 - DO NOT CHANGE THIS VALUE BELOW 3. IF VALUE IS CHANGED, SEGMENTATIONS WILL BE CONSIDERED SLABS IN ea_ants_nonlinear ~line 63 - would need to be changed there, as well.
        end
    end
end

output_image = options.subj.norm.anat.preop.(options.subj.AnchorModality);
output_transform_prefix = fullfile(fileparts(options.subj.norm.transform.forwardBaseName), 'antsout');

ea_mkdir(fileparts(output_image));
ea_mkdir(fileparts(output_transform_prefix));

ea_ants_nonlinear(template, moving, output_image, weights, output_transform_prefix, options);

% Move transformation file
movefile([output_transform_prefix 'Composite.nii.gz'], [options.subj.norm.transform.forwardBaseName, 'ants.nii.gz']);
movefile([output_transform_prefix 'InverseComposite.nii.gz'], [options.subj.norm.transform.inverseBaseName, 'ants.nii.gz']);

ea_apply_normalization(options);

% Add methods dump
modality = regexp(imagePresent, '(?<=_)[^\W_]+(?=\.nii(\.gz)?$)', 'match', 'once');
if options.prefs.machine.normsettings.ants_scrf
    [scit, lcit] = ea_getspacedefcit;
    cits={
        'Avants, B. B., Epstein, C. L., Grossman, M., & Gee, J. C. (2008). Symmetric diffeomorphic image registration with cross-correlation: evaluating automated labeling of elderly and neurodegenerative brain. Medical Image Analysis, 12(1), 26?41. http://doi.org/10.1016/j.media.2007.06.004'
        'Schoenecker, T., Kupsch, A., Kuehn, A. A., Schneider, G.-H., & Hoffmann, K. T. (2009). Automated Optimization of Subcortical Cerebral MR Imaging-Atlas Coregistration for Improved Postoperative Electrode Localization in Deep Brain Stimulation. AJNR Am J Neuroradiol, 30(10), 1914?1921. http://doi.org/10.3174/ajnr.A1741'};
    if ~isempty(lcit)
        cits = [cits;{lcit}];
    end

    ea_methods(options,['Pre- (and post-) operative acquisitions were spatially normalized into ',ea_getspace,' space ',scit,' based on preoperative acquisition(s) (',strjoin(modality, ', '),') using the'...
        ' SyN registration approach as implemented in Advanced Normalization Tools (Avants 2008; http://stnava.github.io/ANTs/).',...
        ' Nonlinear deformation into template space was achieved in five stages: After two linear (rigid followed by affine) steps, ',...
        ' A nonlinear (whole brain) SyN-registration stage was followed by two nonlinear SyN-registrations that consecutively focused on the area of interest ',...
        ' as defined by subcortical masks in Schoenecker 2008.'],cits);
else
    [scit, lcit] = ea_getspacedefcit;
    cits = {'Avants, B. B., Epstein, C. L., Grossman, M., & Gee, J. C. (2008). Symmetric diffeomorphic image registration with cross-correlation: evaluating automated labeling of elderly and neurodegenerative brain. Medical Image Analysis, 12(1), 26?41. http://doi.org/10.1016/j.media.2007.06.004'};
    if ~isempty(lcit)
        cits = [cits;{lcit}];
    end

    ea_methods(options,['Pre- (and post-) operative acquisitions were spatially normalized into ',ea_getspace,' space ',scit,' based on preoperative acquisition(s) (',strjoin(modality, ', '),') using the'...
        ' SyN registration approach as implemented in Advanced Normalization Tools (Avants 2008; http://stnava.github.io/ANTs/).',...
        ' Nonlinear deformation into template space was achieved in three stages: After two linear (rigid followed by affine) steps, ',...
        ' a nonlinear (whole brain) SyN registration stage was added.'],cits);
end

