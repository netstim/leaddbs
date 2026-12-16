function options = ea_prepare_fmri_bids(options)
% Copy rs-fMRI (BOLD) files and BIDS JSON sidecars from rawdata to
% derivatives/preprocessing/func when missing, then refresh options via
% ea_getptopts so all runs are registered under options.subj.preproc.func.

directory = [options.root, options.patientname, filesep];
preprocFuncDir = fullfile(directory, 'preprocessing', 'func');

try
    datasetRoot = regexp(directory, ['^.*(?=\', filesep, 'derivatives)'], 'match', 'once');
    if isempty(datasetRoot)
        return;
    end
    subjId = regexp(options.patientname, '(?<=sub-).+', 'match', 'once');
    if isempty(subjId)
        subjId = options.patientname;
    end

    rawDataDir = fullfile(datasetRoot, 'rawdata', ['sub-', subjId]);
    rawBoldFiles = [dir(fullfile(rawDataDir, '**', '*_bold.nii.gz')); ...
                    dir(fullfile(rawDataDir, '**', '*_bold.nii'))];
    rawBoldFiles = rawBoldFiles(~strncmp({rawBoldFiles.name}, '._', 2));

    if ~isempty(rawBoldFiles)
        if ~isfolder(preprocFuncDir)
            mkdir(preprocFuncDir);
        end

        for i = 1:numel(rawBoldFiles)
            srcBold = fullfile(rawBoldFiles(i).folder, rawBoldFiles(i).name);
            [~, boldBaseName, boldExt] = fileparts(rawBoldFiles(i).name);
            if strcmp(boldExt, '.gz')
                [~, boldBaseName] = fileparts(boldBaseName);
            end
            targetBold = fullfile(preprocFuncDir, [boldBaseName, '.nii']);

            if ~isfile(targetBold)
                fprintf('Copying rs-fMRI from rawdata to preprocessing/func: %s\n', [boldBaseName, '.nii']);
                if strcmp(boldExt, '.gz')
                    gunzip(srcBold, preprocFuncDir);
                else
                    copyfile(srcBold, targetBold);
                end
            end

            % Copy BIDS JSON sidecar if present in rawdata
            srcJson = fullfile(rawBoldFiles(i).folder, [boldBaseName, '.json']);
            targetJson = fullfile(preprocFuncDir, [boldBaseName, '.json']);
            if isfile(srcJson) && ~isfile(targetJson)
                copyfile(srcJson, targetJson);
            end
        end
    end

    % Refresh options so options.subj.{preproc,coreg}.func and options.prefs.* are populated
    options = ea_getptopts(directory, options);
catch ME
    warning('Failed to prepare rs-fMRI files: %s', ME.message);
end
