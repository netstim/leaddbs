function modality = ea_getmodality(BIDSFilePath)
% Extract image modality from BIDS file path

if ~iscell(BIDSFilePath)
    wasChar = 1;
    BIDSFilePath = {BIDSFilePath};
else
    wasChar = 0;
end

modality = cell(size(BIDSFilePath));

for i=1:length(BIDSFilePath)
    try
        parsedStruct = parseBIDSFilePath(BIDSFilePath{i});
        hasAcq = isfield(parsedStruct, 'acq')    && ~isempty(parsedStruct.acq);
        hasSuf = isfield(parsedStruct, 'suffix') && ~isempty(parsedStruct.suffix);
        isCT   = hasSuf && strcmp(parsedStruct.suffix, 'CT');

        if hasAcq && hasSuf && ~isCT
            modality{i} = [parsedStruct.acq '_' parsedStruct.suffix];
        elseif hasSuf
            modality{i} = parsedStruct.suffix;
        elseif hasAcq
            modality{i} = parsedStruct.acq;
        end

        % For DWI-derived b0/fa, qualify with session key so multi-session
        % subjects have distinct struct fields and coregmethod.json keys
        % (e.g. 'preop_b0', 'postop6m_b0').
        if ismember(lower(modality{i}), {'b0', 'fa'}) && ...
                isfield(parsedStruct, 'ses') && ~isempty(parsedStruct.ses)
            modality{i} = matlab.lang.makeValidName([parsedStruct.ses, '_', lower(modality{i})]);
        elseif hasSuf && strcmpi(parsedStruct.suffix, 'boldref')
            modality{i} = build_boldref_modality_key(BIDSFilePath{i});
        end
    catch
        % Fallback for filenames that don't strictly conform to BIDS:
        % strip all key-value entities (e.g. 'sub-XX_', 'ses-preop_',
        % 'desc-preproc_') and use whatever remains as the modality token.
        [~, fname] = fileparts(BIDSFilePath{i});
        modality{i} = regexprep(fname, '[a-zA-Z]+-[^\W_]+_', '');
        if ismember(lower(modality{i}), {'b0', 'fa'})
            sesTok = regexp(fname, '(?<=_ses-)[^_]+', 'match', 'once');
            if ~isempty(sesTok)
                modality{i} = matlab.lang.makeValidName([sesTok, '_', lower(modality{i})]);
            end
        elseif strcmpi(modality{i}, 'boldref')
            modality{i} = build_boldref_modality_key(BIDSFilePath{i});
        end
    end
end

if wasChar
    modality = modality{1};
end


function modKey = build_boldref_modality_key(filePath)
[~, fname] = fileparts(filePath);
fname = regexprep(fname, '\.nii$', '');
parts = {};
for ent = {'ses', 'task', 'acq', 'dir', 'run'}
    tok = regexp(fname, ['(?<=_', ent{1}, '-)[^_]+'], 'match', 'once');
    if ~isempty(tok)
        parts{end+1} = tok;
    end
end
if isempty(parts)
    modKey = 'boldref';
else
    modKey = matlab.lang.makeValidName([strjoin(parts, '_'), '_boldref']);
end
