function rawImages = ea_genrawimagesjson(BIDSRoot, subjId)
% [Re-]generate rawimages json file in case it's not present in subject's
% derivatives folder

% Get all BIDS session images (excluding unsorted)
rawdataFolder = fullfile(GetFullPath(BIDSRoot), 'rawdata', ['sub-', subjId]);
niftiFiles = ea_regexpdir(rawdataFolder, '.*\.nii(\.gz)?$', 1, 'f');
niftiFiles = niftiFiles(~contains(niftiFiles, [filesep, 'unsorted', filesep], 'IgnoreCase', true));
sesPattern = [regexptranslate('escape', filesep), 'ses-[^', regexptranslate('escape', filesep), ']+', regexptranslate('escape', filesep)];
niftiFiles = niftiFiles(~cellfun(@isempty, regexp(niftiFiles, sesPattern, 'once')));

% Iterate all images
rawImages = struct;
for f = 1:length(niftiFiles)
    parsed = parseBIDSFilePath(niftiFiles{f});
    if ~isfield(parsed, 'ses') || isempty(parsed.ses)
        continue;
    end
    session = lower(parsed.ses); % preop, postop, postop6m, ...
    [~, type] = fileparts(parsed.dir); % anat, func, dwi
    parts = {};
    if isfield(parsed, 'task') && ~isempty(parsed.task)
        parts{end+1} = ['task_', parsed.task];
    end
    if isfield(parsed, 'acq') && ~isempty(parsed.acq)
        parts{end+1} = parsed.acq;
    end
    if isfield(parsed, 'run') && ~isempty(parsed.run)
        parts{end+1} = ['run_', parsed.run];
    end
    parts{end+1} = parsed.suffix;
    suffix = matlab.lang.makeValidName(strjoin(parts, '_'));
    [~, value] = ea_niifileparts(niftiFiles{f}); % File name without ext
    rawImages.(session).(type).(suffix) = value;
end

sessions = fieldnames(rawImages);
if numel(sessions) > 1
    priority = {'preop', 'postop'};
    ordered = [priority(ismember(priority, sessions)), sort(setdiff(sessions, priority))'];
    rawImages = orderfields(rawImages, ordered);
end

if isempty(fieldnames(rawImages))
    % Warn in case it's not a miniset
    if ~isfile(fullfile(GetFullPath(BIDSRoot), 'miniset.json'))
        ea_cprintf('CmdWinWarnings', '\nNo raw images found for "%s"!\n', subjId);
    end
    return;
end

fprintf('\n');
ea_cprintf('*Comments', 'Generating rawimages.json for "%s":\n', subjId);

% Get prefs folder
prefsFolder = fullfile(GetFullPath(BIDSRoot), 'derivatives', 'leaddbs', ['sub-', subjId], 'prefs');
ea_mkdir(prefsFolder);

% Save rawimages.json
jsonPath = fullfile(prefsFolder, ['sub-', subjId, '_desc-rawimages.json']);
ea_cprintf('*Comments', '%s\n\n', jsonPath);
savejson('', rawImages, jsonPath);
