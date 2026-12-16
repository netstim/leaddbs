function label = ea_getConnLabel(connectome, subset)
% Return a label for specific connectome

% Patient-specific connectomes
if strcmp(connectome, 'Patient''s fiber tracts')
    label = 'patientFTR';
    return;
elseif startsWith(connectome, 'Patient''s fiber tracts - ')
    sesPart = regexprep(strtrim(erase(connectome, 'Patient''s fiber tracts - ')), '^ses-', '');
    label = ['patientFTR', regexprep(sesPart, '[\W_]', '')];
    return;
elseif strcmp(connectome, 'Patient''s fMRI')
    label = 'patientFMRI';
    return;
elseif startsWith(connectome, 'Patient''s fMRI - ')
    restPart = strtrim(erase(connectome, 'Patient''s fMRI - '));
    parts = regexp(restPart, '[A-Za-z0-9]+', 'match');
    for i = 2:numel(parts)
        parts{i}(1) = upper(parts{i}(1));
    end
    label = ['patientFMRI', strjoin(parts, '')];
    return;
end

% fMRI connectome with subset in the 'connectome' parameter
if contains(connectome, '>')
    subset = regexprep(connectome, '.*> *', ''); % override 'subset' parameter
    connectome = regexprep(connectome, ' *>.*', '');
end

connBaseFolder = ea_getconnectomebase;
connFolder = fullfile(connBaseFolder, {'dMRI', 'fMRI', 'dmri_multitract'}', connectome);
connFolder = connFolder(isfolder(connFolder));

if isempty(connFolder)
    error('Specified connectome "%s" not found!', connectome);
elseif isfile(fullfile(connFolder{1}, 'dataset_info.json'))
    dataset = loadjson(fullfile(connFolder{1}, 'dataset_info.json'));
else
    error('No dataset_info found for the specified connectome "%s"!', connectome);
end

label = dataset.tag;

if exist('subset', 'var')
    label = [label, 'x', regexprep(subset, '[\W_]', '')];
end
