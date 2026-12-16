function varargout=ea_ft_gqi_yeh(options)
% __________________________________________________________________________________
% Copyright (C) 2014 Charite University Medicine Berlin, Movement Disorders Unit
% Andreas Horn

if ischar(options) % return name of method.
    varargout{1}='Generalized Q-Sampling (Yeh et al. 2010)';
    varargout{2}={'SPM8','SPM12'};
    return
end

directory=[options.root,options.patientname,filesep];

[redo, options]=ea_prepare_dti(options);

vizz=0;

% build brain tracking mask in DWI space
if isfield(options.prefs, 'trackingmask') && ~isempty(options.prefs.trackingmask)
    maskPath = fullfile(directory, options.prefs.trackingmask);
else
    [~, b0Name] = fileparts(options.prefs.b0);
    if isfield(options, 'subj') && isfield(options.subj, 'subjId') && ~isempty(options.subj.subjId)
        subjId = options.subj.subjId;
    else
        subjId = options.patientname;
    end
    sesPrefix = ea_getdwiprefix(subjId, b0Name);
    maskPath = fullfile(directory, 'preprocessing', 'dwi', [sesPrefix, 'space-DWI_label-Brain_mask.nii']);
end
if ~isfile(maskPath) || redo || ...
        (isfield(options, 'overwriteapproved') && options.overwriteapproved)
    maskPath = ea_gentrackingmask(options, 1);
end

basedir = [options.earoot, 'ext_libs',filesep,'dsi_studio',filesep];
DSISTUDIO = ea_getExec([basedir, 'dsi_studio'], 'escapePath', 1);

% build .fz file
[~,ftrbase]=fileparts(options.prefs.FTR_unnormalized);
% BIDS: Check for .fz file in connectomics/dMRI/
connectomicsDir = fullfile(directory, 'connectomics', 'dMRI');
if ~exist(connectomicsDir, 'dir')
    mkdir(connectomicsDir);
end
fibFile = fullfile(connectomicsDir, [ftrbase, '.fz']);
legacyFibFile = fullfile(connectomicsDir, [ftrbase, '.fib.gz']);
if ~isfile(legacyFibFile) && isfile([directory, ftrbase, '.fib.gz'])
    legacyFibFile = [directory, ftrbase, '.fib.gz'];
end
if ~isfile(fibFile) && isfile(legacyFibFile) && ~redo && ...
        ~(isfield(options, 'overwriteapproved') && options.overwriteapproved)
    disp('Converting legacy .fib.gz file to .fz...');
    convcmd = [DSISTUDIO, ' --action=img', ...
        ' --source=', ea_path_helper(legacyFibFile), ...
        ' --output=', ea_path_helper(fibFile), ...
        ' --overwrite=1'];
    err = ea_runcmd(convcmd);
    if ~err && isfile(fibFile)
        ea_delete(legacyFibFile);
    else
        ea_warning('Failed to convert legacy .fib.gz file, rebuilding .fz from DWI...');
    end
end
if ~isfile(fibFile) || redo || ...
        (isfield(options, 'overwriteapproved') && options.overwriteapproved)
    disp('Estimating ODF / preparing GQI...');

    ea_prepare_fib_gqi(DSISTUDIO, options, maskPath);

    disp('Done.');
else
    disp('.fz file found, no need to rebuild.');
end

% BIDS: Use paths from connectomics/dMRI/ for FIB and output
ftrFile = fullfile(connectomicsDir, [ftrbase, '.mat']);
ea_delete(ftrFile);
trkcmd=[DSISTUDIO,' --action=trk',...
    ' --method=0',...
    ' --source=',ea_path_helper(fibFile),...
    ' --seed=',ea_path_helper(maskPath),...
    ' --tract_count=', num2str(options.lc.struc.ft.dsistudio.fiber_count),...
    ' --output=',ea_path_helper(ftrFile),...
    ' --max_length=300.0',...
    ' --min_length=10.0',...
    ' --random_seed=0',...
    ' --smoothing=0.2',...
    ' --step_size=0.5',...
    ' --turning_angle=75'];

err=ea_runcmd(trkcmd);
if err
    ea_error(['Fibertracking with dsi_studio failed (error code=',num2str(err),').']);
end

% now store tract in lead-dbs format
disp('Converting fibers...');
fibinfo = load(ftrFile);
fibers = fibinfo.tracts';
idx = double(fibinfo.length)';
clear fibinfo
b0 = spm_vol([directory,options.prefs.b0]);

% Default orientation in DSI-Studio and TrackVis is LPS. Flip the
% coordinates to make the orientation in the MAT file inline with b0 image.
if b0.mat(1)>0  % 'R' is positive x-axis
    % flip x
    disp('Flip positive X-axis to R...');
    fibers(:,1) = b0.dim(1)-1-fibers(:,1);
end
if b0.mat(6)>0  % 'A' is positive y-axis
    %flip y
    disp('Flip positive Y-axis to A...');
    fibers(:,2) = b0.dim(2)-1-fibers(:,2);
end
if b0.mat(11)<0  % 'I' is positive z-axis
    %flip z
    disp('Flip positive Z-axis to I...');
    fibers(:,3) = b0.dim(3)-1-fibers(:,3);
end

% Change ZERO-BASED indexing to ONE-BASED indexing.
fibers(:,1:3) = fibers(:,1:3) + 1;

if vizz
    figure
    thresh=700; % set to a good grey value.
    plot3(fibers(:,1),fibers(:,2),fibers(:,3),'r.')
    hold on
    b0=ea_load_nii([directory,options.prefs.b0]);
    [xx,yy,zz]=ind2sub(size(b0.img),find(b0.img(:)>thresh));
    plot3(xx,yy,zz,'g.')
end

% Store fibers in voxel space of the B0 image (classic Lead-Connectome
% behaviour). The affine of the FTR is kept equal to the B0 affine so that
% downstream code can choose between voxel and mm interpretation
% explicitly.
ftr.ea_fibformat = '1.0';
ftr.fourindex    = 0;               % No 4th column
ftr.fibers       = fibers(:,1:3);   % voxel coordinates after flip + 1-based
ftr.idx          = idx;
ftr.voxmm        = 'vox';
ftr.mat          = b0.mat;

% BIDS: Save fibers in connectomics/dMRI/
connectomicsDir = fullfile(directory, 'connectomics', 'dMRI');
if ~exist(connectomicsDir, 'dir')
    mkdir(connectomicsDir);
end

disp('Saving fibers...');
save(fullfile(connectomicsDir, [ftrbase, '.mat']), '-struct', 'ftr', '-v7.3');
disp('Done.');

fprintf('\nGenerating trk in b0 space...\n');
ea_ftr2trk(fullfile(connectomicsDir, [ftrbase, '.mat']), [directory, options.prefs.b0])


function ea_prepare_fib_gqi(DSISTUDIO, options, maskPath)
directory=[options.root,options.patientname,filesep];
[~,ftrbase]=fileparts(options.prefs.FTR_unnormalized);

% Create temporary SRC file in preprocessing/dwi/
dwiDir = fullfile(directory, 'preprocessing', 'dwi');
if ~isfolder(dwiDir)
    mkdir(dwiDir);
end
srcFile = fullfile(dwiDir, 'tmp_dti.sz');
ea_delete(srcFile);
cleanupSrc = onCleanup(@() ea_delete(srcFile));
cmd = [DSISTUDIO,' --action=src --source=',ea_path_helper([directory,options.prefs.dti]),...
       ' --bval=',ea_path_helper([directory,options.prefs.bval]),...
       ' --bvec=',ea_path_helper([directory,options.prefs.bvec]),...
       ' --output=',ea_path_helper(srcFile),...
       ' --sort_b_table=0',...
       ' --overwrite=1'];

err = ea_runcmd(cmd);

if err || ~isfile(srcFile)
    ea_error('DSI studio failed to generate the SRC file!', simpleStack=1);
end

% Create FIB file (BIDS: save in connectomics/dMRI/)
connectomicsDir = fullfile(directory, 'connectomics', 'dMRI');
if ~exist(connectomicsDir, 'dir')
    mkdir(connectomicsDir);
end
fibFile = fullfile(connectomicsDir, [ftrbase, '.fz']);
ea_delete(fibFile);
ea_delete(fullfile(connectomicsDir, [ftrbase, '.fib.gz']));
ea_delete([directory, ftrbase, '.fib.gz']);
cmd = [DSISTUDIO,' --action=rec --source=',ea_path_helper(srcFile),...
       ' --dti_ignore_high_b=1',...
       ' --mask=',ea_path_helper(maskPath),...
       ' --method=4',...
       ' --param=1.25',...
       ' --check_btable=0',...
       ' --make_isotropic=0',...
       ' --other_output=fa,rd,iso,rdi',...
       ' --output=',ea_path_helper(fibFile),...
       ' --overwrite=1'];

err = ea_runcmd(cmd);

if err || ~isfile(fibFile)
    ea_error('DSI studio failed to generate the FIB file!', simpleStack=1);
end

%% add methods dump:
cits={
    'Yeh, F.-C., Wedeen, V. J., & Tseng, W.-Y. I. (2010). Generalized q-sampling imaging. IEEE Transactions on Medical Imaging, 29(9), 1626?1635. http://doi.org/10.1109/TMI.2010.2045126'
    'Ashburner, J., & Friston, K. J. (2005). Unified segmentation., 26(3), 839?851. http://doi.org/10.1016/j.neuroimage.2005.02.018'
    };
ea_methods(options,['A whole-brain fiber-set was estimated based using the Generalized q-sampling imaging (GQI) approach (Yeh 2010) as implemented in DSI-Studio (http://dsi-studio.labsolver.org).',...
    ' GQI is a model-free method that calculates the orientational distribution of the density of diffusing water.',...
    ' Fibers were sampled within a white-matter mask that was estimated using the anatomical acquisition by applying the Unified Segmentation approach (Ashburner 2005) as implemented in ',spm('ver'),'. This mask was linearly co-registered to the b0-weighted series.'],cits);
