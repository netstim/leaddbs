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

    % Populate options.prefs from existing preprocessing/dwi file
    if isempty(firstDwiBaseNorm) && isfolder(derivDwiDir)
        dwiFiles = dir(fullfile(derivDwiDir, '*_dwi.nii'));
        dwiFiles = dwiFiles(~strncmp({dwiFiles.name}, '._', 2));
        if ~isempty(dwiFiles)
            [~, firstDwiBaseNorm] = fileparts(dwiFiles(1).name);
        end
    end

    if ~isempty(firstDwiBaseNorm)
        sesPrefix = ea_getdwiprefix(subjId, firstDwiBaseNorm);
        options.prefs.dti = fullfile('preprocessing', 'dwi', [firstDwiBaseNorm, '.nii']);
        options.prefs.bval = fullfile('preprocessing', 'dwi', [firstDwiBaseNorm, '.bval']);
        options.prefs.bvec = fullfile('preprocessing', 'dwi', [firstDwiBaseNorm, '.bvec']);
        options.prefs.b0 = fullfile('preprocessing', 'dwi', [sesPrefix, 'b0.nii']);
        options.prefs.fa = fullfile('preprocessing', 'dwi', [sesPrefix, 'fa.nii']);
        options.prefs.fa2anat = fullfile('coregistration', 'anat', [sesPrefix, 'space-anchorNative_fa.nii']);
        options.prefs.trackingmask = fullfile('preprocessing', 'dwi', [sesPrefix, 'space-DWI_label-Brain_mask.nii']);
        options.prefs.FTR_unnormalized = fullfile('connectomics', 'dMRI', 'FTR.mat');
        options.prefs.FTR_normalized = fullfile('connectomics', 'dMRI', 'FTR_normalized.mat');

        options.subj.preproc.dwi.dir = derivDwiDir;
        options.subj.preproc.dwi.dwi = fullfile(directory, options.prefs.dti);
        options.subj.preproc.dwi.bval = fullfile(directory, options.prefs.bval);
        options.subj.preproc.dwi.bvec = fullfile(directory, options.prefs.bvec);
        options.subj.preproc.dwi.b0 = fullfile(directory, options.prefs.b0);
        options.subj.preproc.dwi.fa = fullfile(directory, options.prefs.fa);
        options.subj.preproc.dwi.mask = fullfile(directory, options.prefs.trackingmask);
    end
catch ME
    warning('Failed to prepare DWI files: %s', ME.message);
end
