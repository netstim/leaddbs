function options = ea_prepare_fmri_bids(options)
% Copy rs-fMRI (BOLD) files from BIDS rawdata to derivatives/preprocessing/func
% when missing, and populate options.prefs.rest (and pprest if present).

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

    % Copy any missing BOLD files from rawdata to preprocessing/func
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
        end
    end

    % Update options.prefs.rest to the first unpreprocessed BOLD file in preprocessing/func
    if isfolder(preprocFuncDir)
        boldFiles = dir(fullfile(preprocFuncDir, '*_bold.nii'));
        boldFiles = boldFiles(~strncmp({boldFiles.name}, '._', 2));
        boldFiles = boldFiles(~startsWith({boldFiles.name}, {'mean', 'r', 'sr', 'hdmean'}));
        if ~isempty(boldFiles)
            fullBoldPath = fullfile(boldFiles(1).folder, boldFiles(1).name);
            options.prefs.rest = strrep(fullBoldPath, directory, '');
            [fDir, fName, fExt] = fileparts(fullBoldPath);
            srFile = fullfile(fDir, ['sr', fName, fExt]);
            if isfile(srFile)
                options.prefs.pprest = strrep(srFile, directory, '');
            end
        end
    end
catch ME
    warning('Failed to prepare rs-fMRI files: %s', ME.message);
end
