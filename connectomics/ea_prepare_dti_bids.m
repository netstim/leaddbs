function options = ea_prepare_dti_bids(options)
% Copy DWI files from BIDS rawdata to derivatives/preprocessing/dwi with
% BIDS-compliant names when missing, and populate DWI paths in options.

directory = [options.root, options.patientname, filesep];
derivDwiDir = fullfile(directory, 'preprocessing', 'dwi');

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

    % Find DWI files in rawdata (search recursively).
    % Accept both BIDS standard '_dwi' and legacy '_DTI' suffixes.
    rawDwiFiles = [dir(fullfile(rawDataDir, '**', '*_dwi.nii.gz')); ...
                   dir(fullfile(rawDataDir, '**', '*_DTI.nii.gz')); ...
                   dir(fullfile(rawDataDir, '**', '*_dwi.nii')); ...
                   dir(fullfile(rawDataDir, '**', '*_DTI.nii'))];
    rawDwiFiles = rawDwiFiles(~strncmp({rawDwiFiles.name}, '._', 2));

    firstDwiBaseNorm = '';
    if ~isempty(rawDwiFiles)
        if ~isfolder(derivDwiDir)
            mkdir(derivDwiDir);
        end

        for i = 1:numel(rawDwiFiles)
            rawDwiPath = fullfile(rawDwiFiles(i).folder, rawDwiFiles(i).name);
            [~, dwiBaseName, dwiExt] = fileparts(rawDwiPath);
            if strcmp(dwiExt, '.gz')
                [~, dwiBaseName] = fileparts(dwiBaseName);
            end

            % Normalize suffix to '_dwi' regardless of source naming (_DTI -> _dwi)
            dwiBaseNameNorm = regexprep(dwiBaseName, '_DTI$', '_dwi');
            if isempty(firstDwiBaseNorm)
                firstDwiBaseNorm = dwiBaseNameNorm;
            end

            targetDwi = fullfile(derivDwiDir, [dwiBaseNameNorm, '.nii']);
            if ~isfile(targetDwi)
                if strcmp(dwiExt, '.gz')
                    gunzip(rawDwiPath, derivDwiDir);
                    if ~strcmp(dwiBaseName, dwiBaseNameNorm)
                        movefile(fullfile(derivDwiDir, [dwiBaseName, '.nii']), targetDwi);
                    end
                else
                    copyfile(rawDwiPath, targetDwi);
                end
                fprintf('DWI file prepared: %s\n', targetDwi);
            end

            % Copy .bval and .bvec (source uses original name, target uses normalized)
            rawDwiDir = rawDwiFiles(i).folder;
            rawBval = fullfile(rawDwiDir, [dwiBaseName, '.bval']);
            rawBvec = fullfile(rawDwiDir, [dwiBaseName, '.bvec']);
            targetBval = fullfile(derivDwiDir, [dwiBaseNameNorm, '.bval']);
            targetBvec = fullfile(derivDwiDir, [dwiBaseNameNorm, '.bvec']);

            if isfile(rawBval) && ~isfile(targetBval)
                copyfile(rawBval, targetBval);
            end
            if isfile(rawBvec) && ~isfile(targetBvec)
                copyfile(rawBvec, targetBvec);
            end
        end
    end

    % Refresh DWI structs & prefs via ea_getptopts if in BIDS dataset
    if isfield(options, 'subj') && isfield(options.subj, 'subjDir') && isfolder(options.subj.subjDir)
        options = ea_getptopts(options.subj.subjDir, options);
    end
catch ME
    warning('Failed to prepare DWI files: %s', ME.message);
end
