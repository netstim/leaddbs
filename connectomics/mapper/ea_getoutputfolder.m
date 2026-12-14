function outputfolder = ea_getoutputfolder(sfile,con)
prefs = ea_prefs;
if startsWith(con, 'Patient''s fiber tracts')
    % Keep patient-specific label (preserving session suffix when present)
elseif strcmp(con, prefs.FTR_normalized) || ...
        strcmp(con, strrep(prefs.FTR_unnormalized, '.mat', '_anat.mat')) || ...
        startsWith(con, fullfile('connectomics', 'dMRI'))
    con = 'Patient''s fiber tracts';
else
    con = strrep(con, '>', '_');
end

outputfolder = [fileparts(sfile{1}), filesep, con, filesep];
if ~exist(outputfolder, 'dir')
    mkdir(outputfolder);
end
