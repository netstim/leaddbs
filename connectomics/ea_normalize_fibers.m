function ea_normalize_fibers(options)
% Normalize fiber to MNI space

vizz=1; % turn this value to 1 to visualize fiber normalization (option for debugging only, this will drastically slow down the process).
cleanse_fibers=0; % deletes everything outside the white matter of the template.
directory=[options.root,options.patientname,filesep];

% create unnormalized trackvis version
[~,ftrfname]=fileparts(options.prefs.FTR_unnormalized);
connectomicsDir = fullfile(directory, 'connectomics', 'dMRI');
try
	if ~exist(fullfile(connectomicsDir, [ftrfname, '.trk']), 'file')
        fprintf('\nExporting unnormalized fibers to TrackVis...\n');
        ea_ftr2trk(fullfile(connectomicsDir, [ftrfname, '.mat']), [directory, options.prefs.b0]);
        disp('Done.');
	end
end

% get transform from b0 to anat and affine matrix of anat
[refb0,refanat,refnorm,whichnormmethod]=ea_checktransform(options);

% plot reference volumes
if vizz
    figure('color','w','name',['Fibertrack normalization: ',options.patientname],'numbertitle','off');
    % plot b0, voxel space
    b0=ea_load_nii(refb0);
    subplot(1,3,1);
    title('b0 space');
    [xx,yy,zz]=ind2sub(size(b0.img),find(b0.img>max(b0.img(:))/7));
    plot3(xx(1:10:end),yy(1:10:end),zz(1:10:end),'.','color',[0.9598    0.9218    0.0948]);
    axis vis3d off tight equal;
    title('b0 space');
    hold on

    % plot anat, voxel space
    anat=ea_load_nii(refanat);
    subplot(1,3,2);
    title('anat space');
    [xx,yy,zz]=ind2sub(size(anat.img),find(anat.img>max(anat.img(:))/3));
    plot3(xx(1:1000:end),yy(1:1000:end),zz(1:1000:end),'.','color',[0.9598    0.9218    0.0948]);
    axis vis3d off tight equal;
    title('anat space');
    hold on

    % plot MNI, world space
    mni=ea_load_nii(refnorm);
    subplot(1,3,3);
    title('MNI space');
    [xx,yy,zz]=ind2sub(size(mni.img),find(mni.img>max(mni.img(:))/3));
    XYZ_mm=[xx,yy,zz,ones(length(xx),1)]*mni.mat';
    plot3(XYZ_mm(1:10000:end,1),XYZ_mm(1:10000:end,2),XYZ_mm(1:10000:end,3),'.','color',[0.9598    0.9218    0.0948]);
    axis vis3d off tight equal;
    title('MNI space');
    hold on
end

% load fibers
% BIDS: Load from connectomics/dMRI/
connectomicsDir = fullfile(directory, 'connectomics', 'dMRI');
ftrPath = fullfile(connectomicsDir, [ftrfname, '.mat']);
if ~exist(ftrPath, 'file')
    % Fallback: try classic root location
    ftrPath = [directory, options.prefs.FTR_unnormalized];
end
[fibers,idx]=ea_loadfibertracts(ftrPath);

% plot unnormalized fibers
maxvisfiber = 100000;
if vizz
    if size(fibers,1) > maxvisfiber
        thisfib=fibers(1:maxvisfiber,:);
    else
        thisfib=fibers;
    end
    subplot(1,3,1)
    plot3(thisfib(:,1),thisfib(:,2),thisfib(:,3),'.','color',[0.1707    0.2919    0.7792]);
end

fprintf('\nNormalizing fibers...\n');

%% Normalize fibers

%% map from b0 voxel space to anat mm and voxel space
fprintf('\nMapping from b0 to anat...\n');

% LC-only: resolve real anatomical anchor (ignore SPM/coreg intermediates)
[options, ~, anatNameResolved] = ea_lc_resolve_anat_anchor(options);
if isempty(anatNameResolved)
    ea_error('Anatomical anchor not found for fiber normalization. Please ensure a preprocessed T1/T2 exists.');
end

[~, mov] = fileparts(options.prefs.b0);
[~, fix] = fileparts(options.prefs.prenii_unnormalized);
[~, b0Name] = ea_niifileparts(options.prefs.b0);
anatName = anatNameResolved;

searchDirs = {
    fullfile(directory, 'coregistration', 'anat')
    fullfile(directory, 'coregistration', 'transformations')
    fullfile(directory, 'preprocessing', 'anat')
    fullfile(directory, 'preprocessing', 'dwi')
    directory
};

% For BIDS: search in coregistration/transformations and preprocessing dirs
if strcmp(options.coregmr.method, 'ANTs') && options.coregb0.addSyN
    % BIDS FIX: Use dir() instead of ea_regexpdir for ANTs files
    transform = {};
    for iDir = 1:length(searchDirs)
        if exist(searchDirs{iDir}, 'dir')
            % Search for ANTs composite files
            pattern = [mov, '2', fix, '*Composite.nii.gz'];
            files = dir(fullfile(searchDirs{iDir}, pattern));
            if ~isempty(files)
                % Return both forward and inverse if they exist
                for iFile = 1:length(files)
                    transform{end+1} = fullfile(searchDirs{iDir}, files(iFile).name);
                end
                break;
            end
        end
    end
else
    % Resolve method actually used for this session's B0 from BIDS coregistration log first
    b0Mod = ea_getmodality(options.prefs.b0);
    b0Method = '';
    if isfield(options, 'subj') && isfield(options.subj, 'coreg') && ...
            isfield(options.subj.coreg, 'log') && isfile(options.subj.coreg.log.method)
        try
            coregJson = loadjson(options.subj.coreg.log.method);
            if isfield(coregJson, 'method')
                if isfield(coregJson.method, b0Mod)
                    b0Method = coregJson.method.(b0Mod);
                elseif strcmpi(b0Mod, 'preop_b0') && isfield(coregJson.method, 'b0')
                    b0Method = coregJson.method.b0;
                end
            end
        catch
        end
    end
    if isempty(b0Method)
        b0Method = options.coregmr.method;
    end

    % Extract just the method name without version/citation info
    coregmethod = strrep(b0Method, 'Hybrid SPM & ', '');
    % Remove everything after and including the first space or parenthesis
    coregmethod = regexp(coregmethod, '^[^\s\(]+', 'match', 'once');
    if isempty(coregmethod)
        coregmethod = 'spm'; % fallback
    end
    options.coregmr.method = coregmethod;

    transform = {};

    % 1. Primary: standard BIDS transform in coregistration/transformations/
    xfmSuffix = [lower(coregmethod), '.mat'];
    if isfield(options, 'subj') && isfield(options.subj, 'coreg') && ...
            isfield(options.subj.coreg, 'transform')
        fwdBase = '';
        if isfield(options.subj.coreg.transform, b0Mod)
            fwdBase = options.subj.coreg.transform.(b0Mod).forwardBaseName;
        elseif isfield(options.subj.coreg.transform, 'b0')
            fwdBase = options.subj.coreg.transform.b0.forwardBaseName;
        end
        if ~isempty(fwdBase)
            cand = [fwdBase, xfmSuffix];
            if isfile(cand)
                transform = {cand};
            else
                legacyCand = regexprep(cand, '_ses-[^_]+(?=_from-)', '');
                if ~strcmp(legacyCand, cand) && isfile(legacyCand)
                    transform = {legacyCand};
                end
            end
        end
    end
    if isempty(transform)
        xfmDir = fullfile(directory, 'coregistration', 'transformations');
        if isfolder(xfmDir)
            files = dir(fullfile(xfmDir, ['*_from-DWI_to-anchorNative_desc-', xfmSuffix]));
            if ~isempty(files)
                transform = {fullfile(files(end).folder, files(end).name)};
            end
        end
    end

    % 2. Fallback: legacy b02anat_*.mat naming
    if isempty(transform)
        patternExact = [b0Name, '2', anatName, '_', lower(coregmethod), '*.mat'];
        for iDir = 1:length(searchDirs)
            if ~exist(searchDirs{iDir}, 'dir')
                continue;
            end
            files = dir(fullfile(searchDirs{iDir}, patternExact));
            if ~isempty(files)
                transform = {fullfile(searchDirs{iDir}, files(end).name)};
                break;
            end
        end
    end

    % 3. Fallback: forward mats starting with b0Name2anatName_ + method token
    if isempty(transform)
        fwdPrefix = [b0Name, '2', anatName, '_'];
        for iDir = 1:length(searchDirs)
            if ~exist(searchDirs{iDir}, 'dir')
                continue;
            end
            files = dir(fullfile(searchDirs{iDir}, '*.mat'));
            hits = {};
            for iFile = 1:length(files)
                nm = files(iFile).name;
                if startsWith(nm, fwdPrefix) && ~contains(nm, '_seg8') && ...
                        (contains(nm, ['_', lower(coregmethod)]) || contains(nm, 'Composite'))
                    hits{end+1} = fullfile(searchDirs{iDir}, nm);
                end
            end
            if ~isempty(hits)
                transform = hits(end);
                break;
            end
        end
    end
end

if isempty(transform)
    fprintf('ERROR: No transformation found!\n');
    fprintf('Available files in preprocessing/anat:\n');
    if exist(fullfile(directory, 'preprocessing', 'anat'), 'dir')
        allFiles = dir(fullfile(directory, 'preprocessing', 'anat', '*.mat'));
        for i = 1:length(allFiles)
            fprintf('  %s\n', allFiles(i).name);
        end
    end
    fprintf('Available files in preprocessing/dwi:\n');
    if exist(fullfile(directory, 'preprocessing', 'dwi'), 'dir')
        allFiles = dir(fullfile(directory, 'preprocessing', 'dwi', '*.mat'));
        for i = 1:length(allFiles)
            fprintf('  %s\n', allFiles(i).name);
        end
    end
    ea_error('Coregistration transformation not found. Please ensure coregistration between b0 and anatomical has been completed before running fiber normalization.');
end

if strcmp(options.coregmr.method, 'ANTs') && options.coregb0.addSyN
    % For ANTs: use the transform we found
    if ~isempty(transform)
        xfmPath = transform{1};
        % Find the InverseComposite version
        xfmPath = regexprep(xfmPath, 'Composite', 'InverseComposite');
        if ~exist(xfmPath, 'file')
            % If InverseComposite doesn't exist, construct the path
            xfmDir = fullfile(directory, 'coregistration', 'transformations');
            xfmPath = fullfile(xfmDir, [mov, '2', fix, 'InverseComposite.nii.gz']);
        end
    else
        % Fallback: construct expected path
        xfmDir = fullfile(directory, 'coregistration', 'transformations');
        xfmPath = fullfile(xfmDir, [mov, '2', fix, 'InverseComposite.nii.gz']);
    end
    [~, wfibsvox_anat] = ea_map_coords(fibers(:,1:3)', ...
                                       refb0, ...
                                       xfmPath, ...
                                       refanat, 'ANTs');
else
    % For SPM/FSL: use .mat file
    if ~isempty(transform)
        xfmPath = transform{1};
    else
        % Fallback: construct expected path in preprocessing/anat
        xfmPath = fullfile(directory, 'preprocessing', 'anat', [mov, '2', fix, '.mat']);
    end
    [~, wfibsvox_anat] = ea_map_coords(fibers(:,1:3)', ...
                                       refb0, ...
                                       xfmPath, ...
                                       refanat, ...
                                       options.coregmr.method);
end

wfibsvox_anat = wfibsvox_anat';

% BIDS: Save intermediate anat-space fibers in connectomics/dMRI/
connectomicsDir = fullfile(directory, 'connectomics', 'dMRI');
if ~exist(connectomicsDir, 'dir')
    mkdir(connectomicsDir);
end
if isfield(options.prefs, 'FTR_anat') && ~isempty(options.prefs.FTR_anat)
    [~, ftrAnatBase] = fileparts(options.prefs.FTR_anat);
    ftrAnatPath = fullfile(connectomicsDir, [ftrAnatBase, '.mat']);
else
    ftrAnatPath = fullfile(connectomicsDir, [ftrfname, '_anat.mat']);
end

% BIDS FIX: Fibers are now [N x 3], no 4th column
ea_savefibertracts(ftrAnatPath, wfibsvox_anat, idx, 'vox', refanat);
fprintf('\nGenerating trk in anat space...\n');
ea_ftr2trk(ftrAnatPath, refanat);

% plot fibers in anat space
if vizz
    if size(wfibsvox_anat,1) > maxvisfiber
        thisfib=wfibsvox_anat(1:maxvisfiber,:);
    else
        thisfib=wfibsvox_anat;
    end
    subplot(1,3,2)
    plot3(thisfib(:,1),thisfib(:,2),thisfib(:,3),'.','color',[0.1707    0.2919    0.7792]);
end

%% map from anat voxel space to mni mm and voxel space
fprintf('\nMapping from anat to mni...\n');

% Get BIDS-compliant transformation files
transformfiles = ea_gettransformfiles(options);

% Use inverse transform (from native to MNI)
% Note: ea_map_coords will add the appropriate extension if needed
if exist(transformfiles.inverse, 'file')
    inverseTransform = transformfiles.inverse;
else
    % Fallback to classic naming (ea_map_coords will add extension)
    inverseTransform = [directory,'inverseTransform'];
end

% Determine transformation method from whichnormmethod
if contains(whichnormmethod, 'ANTs', 'IgnoreCase', true)
    transformmethod = 'ANTs';
elseif contains(whichnormmethod, 'SPM', 'IgnoreCase', true)
    transformmethod = 'SPM';
elseif contains(whichnormmethod, 'FNIRT', 'IgnoreCase', true)
    transformmethod = 'FSL';
else
    transformmethod = 'ANTs'; % default
end

[wfibsmm_mni, wfibsvox_mni] = ea_map_coords(wfibsvox_anat', ...
                                            refanat, ...
                                            inverseTransform, ...
                                            refnorm, ...
                                            transformmethod);

wfibsmm_mni = wfibsmm_mni';
wfibsvox_mni = wfibsvox_mni';

fprintf('\nNormalization done.\n');

%% cleansing fibers..
if cleanse_fibers % delete anything too far from wm.
    ea_error('Clease fibers not supported at present');
    mnimask=spm_read_vols(spm_vol(refnorm)); % FIX_ME: NEED WM VOLUME OF mni_hires_t2.nii
    mnimask=mnimask>0.01;
    todelete = ~mnimask(sub2ind(size(mnimask),round(wfibsvox_mni(:,1)),round(wfibsvox_mni(:,2)),round(wfibsvox_mni(:,3))));

    wfibsmm_mni(todelete,:)=[];
    wfibsvox_mni(todelete,:)=[];
end

% plot fibers in MNI space
if vizz
    if size(wfibsmm_mni,1) > maxvisfiber
        thisfib=wfibsmm_mni(1:maxvisfiber,:);
    else
        thisfib=wfibsmm_mni;
    end
    subplot(1,3,3)
    plot3(thisfib(:,1),thisfib(:,2),thisfib(:,3),'.','color',[0.1707    0.2919    0.7792]);
    drawnow;
end

%% export fibers
[~,ftrbase]=fileparts(options.prefs.FTR_normalized);
if ~exist([directory,'connectomics',filesep,'dMRI'],'file')
    mkdir([directory,'connectomics',filesep,'dMRI']);
end
% BIDS FIX: Fibers are now [N x 3], no 4th column
ea_savefibertracts([directory,'connectomics',filesep,'dMRI',filesep,ftrbase,'.mat'], wfibsmm_mni, idx, 'mm');

%% create normalized trackvis version
fprintf('\nExporting normalized fibers to TrackVis...\n');

ea_ftr2trk([directory,'connectomics',filesep,'dMRI',filesep,ftrbase,'.mat']); % export normalized ftr to .trk
disp('Done.');

%% add methods dump:
cits={
    'Horn, A., Ostwald, D., Reisert, M., & Blankenburg, F. (2014). The structural-functional connectome and the default mode network of the human brain. NeuroImage, 102 Pt 1, 142-151. http://doi.org/10.1016/j.neuroimage.2013.09.069'
    'Horn, A., & Kuehn, A. A. (2015). Lead-DBS: a toolbox for deep brain stimulation electrode localizations and visualizations. NeuroImage, 107, 127-135. http://doi.org/10.1016/j.neuroimage.2014.12.002'
    'Horn, A., & Blankenburg, F. (2016). Toward a standardized structural-functional group connectome in MNI space. NeuroImage, 124(Pt A), 310-322. http://doi.org/10.1016/j.neuroimage.2015.08.048'
    };
ea_methods(options,['The whole-brain fiber set was normalized into standard-stereotactic space following the approach described in (Horn 2014, Horn 2016) as ',...
    ' implemented in Lead-DBS software (Horn 2015; www.lead-dbs.org).'],...
    cits);


function [refb0,refanat,refnorm,whichnormmethod]=ea_checktransform(options)
directory=[options.root,options.patientname,filesep];

% check normalization routine used, determine template
[whichnormmethod,refnorm]=ea_whichnormmethod(directory);
if isempty(whichnormmethod)
    ea_error('Please run normalization for this subject first.');
end

% determine the refimage for b0 and anat space visualization
% Primary definition (classic Lead-DBS behaviour)
refb0 = [directory, options.prefs.b0];
refanat = [directory, options.prefs.prenii_unnormalized];
if ~isfile(refanat)
    ea_error('Please run coregistration for this subject first.');
end

% BIDS fix: if the expected b0 image in the subject root does not exist,
% search common preprocessing/coregistration locations for a suitable b0.
if ~exist(refb0, 'file')
    % Candidate search directories (ordered by preference)
    searchDirs = {
        fullfile(directory, 'preprocessing', 'dwi')
        fullfile(directory, 'coregistration', 'dwi')
        directory
    };
    foundB0 = '';
    for iDir = 1:numel(searchDirs)
        if ~exist(searchDirs{iDir}, 'dir')
            continue;
        end
        % Typical Lead-DBS/BIDS naming: contains "b0" in filename
        files = dir(fullfile(searchDirs{iDir}, '*b0*.nii*'));
        if ~isempty(files)
            % Take the last match (often the most recent / most specific)
            foundB0 = fullfile(searchDirs{iDir}, files(end).name);
            break;
        end
    end
    if ~isempty(foundB0)
        fprintf('INFO ea_checktransform: Using fallback b0 image: %s\n', foundB0);
        refb0 = foundB0;
    else
        % No existing b0 found anywhere. At this point the main pipeline
        % (ea_autocoord) should already have run the DWI preparation step
        % (ea_prepare_dti_bids/ea_exportb0) whenever any structural
        % Lead-Connectome option is enabled. If we still do not find a b0
        % image here, this indicates that DWI data have not been prepared
        % correctly and we should stop with a clear error instead of
        % silently trying to re-run preprocessing from within this helper.
        ea_error(['No b0 image found in expected locations. ', ...
                  'Please ensure that DWI preparation has been run ', ...
                  '(via structural Lead-Connectome options in the main GUI) ', ...
                  'before fiber normalization.']);
    end
end

% determine the template for fiber normalization and visualization
if ismember(whichnormmethod,{'ea_normalize_spmshoot','ea_normalize_spmdartel','ea_normalize_spmnewseg'})
	refnorm=[refnorm,',2'];
end

% BIDS fix: If template doesn't exist, use brainmask as fallback
if ~exist(refnorm, 'file')
    % Try .gz version
    if exist([refnorm, '.gz'], 'file')
        refnorm = [refnorm, '.gz'];
    else
        % Fallback to brainmask (same MNI space, just different modality)
        % Extract space name from refnorm path
        [refnorm_dir, refnorm_name] = fileparts(refnorm);
        brainmask = fullfile(refnorm_dir, 'brainmask.nii.gz');
        if exist(brainmask, 'file')
            fprintf('Template %s not found, using brainmask as reference for coordinate transformation.\n', refnorm_name);
            refnorm = brainmask;
        else
            ea_error('Template file not found: %s. Please download Lead-DBS templates.', refnorm);
        end
    end
end
