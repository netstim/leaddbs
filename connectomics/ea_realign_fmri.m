function options = ea_realign_fmri(options)
% Realign a 4D fMRI BOLD volume with SPM12 and rename outputs to BIDS names:
%   <prefix>desc-realigned_bold.nii
%   <prefix>boldref.nii
%   <prefix>desc-confounds_motion.txt
% Skips realignment when outputs already exist (unless overwriteapproved is set).

directory = [options.root, options.patientname, filesep];
overwrite = isfield(options, 'overwriteapproved') && options.overwriteapproved;

boldFile = fullfile(directory, options.prefs.rest);
if ~isfile(boldFile)
    return;
end

isBIDS = isfield(options, 'prefs') && isfield(options.prefs, 'rest_realigned') && ...
    ~isempty(options.prefs.rest_realigned);

if isBIDS
    targetRealigned = fullfile(directory, options.prefs.rest_realigned);
    targetBoldref   = fullfile(directory, options.prefs.rest_boldref);
    targetRp        = fullfile(directory, options.prefs.rest_rp);
else
    targetRealigned = fullfile(directory, ea_prependFilename(options.prefs.rest, 'r'));
    targetBoldref   = fullfile(directory, ea_prependFilename(options.prefs.rest, 'mean'));
    [rDir, rName]   = fileparts(boldFile);
    targetRp        = fullfile(rDir, ['rp_', rName, '.txt']);
end

if ~overwrite && isfile(targetRealigned) && isfile(targetRp)
    if ~isfile(targetBoldref)
        ea_meanimage(targetRealigned, targetBoldref);
    end
    return;
end

V = spm_vol(boldFile);
signallength = length(V);

% Preserve original BOLD header (SPM realign modifies source header in place)
[bDir, bName, bExt] = fileparts(boldFile);
restbackup = fullfile(bDir, [bName, '_origbackup', bExt]);
copyfile(boldFile, restbackup);

try
    disp(['Realignment of rs-fMRI data: ', options.prefs.rest, '...']);
    filetimepts = ea_appendVolNum(boldFile, 1:signallength);
    matlabbatch{1}.spm.spatial.realign.estwrite.data = {filetimepts};
    matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.quality = 1;
    matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.sep = 4;
    matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.fwhm = 5;
    matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.rtm = 0;
    matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.interp = 2;
    matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.wrap = [0 0 0];
    matlabbatch{1}.spm.spatial.realign.estwrite.eoptions.weight = {''};
    matlabbatch{1}.spm.spatial.realign.estwrite.roptions.which = [2 1];
    matlabbatch{1}.spm.spatial.realign.estwrite.roptions.interp = 4;
    matlabbatch{1}.spm.spatial.realign.estwrite.roptions.wrap = [0 0 0];
    matlabbatch{1}.spm.spatial.realign.estwrite.roptions.mask = 1;
    matlabbatch{1}.spm.spatial.realign.estwrite.roptions.prefix = 'r';
    spm_jobman('run', {matlabbatch});
    clear matlabbatch;
    disp('Done.');
catch ME
    if isfile(restbackup)
        movefile(restbackup, boldFile, 'f');
    end
    rethrow(ME);
end

movefile(restbackup, boldFile, 'f');
ea_delete(fullfile(bDir, [bName, '.mat']));

% Move SPM outputs (r*, mean*, rp_*.txt) to standardized BIDS names
spmRealigned = fullfile(bDir, ['r', bName, bExt]);
spmMean      = fullfile(bDir, ['mean', bName, bExt]);
spmRp        = fullfile(bDir, ['rp_', bName, '.txt']);

if isfile(spmRealigned) && ~strcmp(spmRealigned, targetRealigned)
    movefile(spmRealigned, targetRealigned, 'f');
end
if isfile(spmMean) && ~strcmp(spmMean, targetBoldref)
    movefile(spmMean, targetBoldref, 'f');
elseif ~isfile(targetBoldref) && isfile(targetRealigned)
    ea_meanimage(targetRealigned, targetBoldref);
end
if isfile(spmRp) && ~strcmp(spmRp, targetRp)
    movefile(spmRp, targetRp, 'f');
end
