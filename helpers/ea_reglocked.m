function locked = ea_reglocked(options, imagePath)
% Check if registration is locked (has been approved).
% Return 1 if so, otherwise return 0.

if isfield(options, 'overwriteapproved') && options.overwriteapproved
    locked = 0;
    return
end

% Check pipeline keyword — image may be directly in pipeline/ (legacy)
% or in a subdirectory like pipeline/anat/ (BIDS).
[~, p1] = fileparts(fileparts(imagePath));        % one level up from file
[~, p2] = fileparts(fileparts(fileparts(imagePath))); % two levels up
if ismember(p1, {'coregistration', 'normalization', 'brainshift'})
    pipeline = p1;
else
    pipeline = p2;
end
switch pipeline
    case 'coregistration'
        key = 'coreg';
    case 'normalization'
        key = 'norm';
    case 'brainshift'
        key = 'brainshift';
end

% Check log file
logFile = options.subj.(key).log.method;
if isfile(logFile)
    % Load method log
    json = loadjson(logFile);

    % Extract image modality
    modality = ea_getmodality(imagePath);

    % Check approval status
    switch key
        case 'coreg'
            try % Field might not exist.
                locked = json.approval.(modality);
            catch
                % Backward compatibility: preop_b0/preop_fa -> legacy b0/fa
                if strcmpi(modality, 'preop_b0') && isfield(json, 'approval') && isfield(json.approval, 'b0')
                    locked = json.approval.b0;
                elseif strcmpi(modality, 'preop_fa') && isfield(json, 'approval') && isfield(json.approval, 'fa')
                    locked = json.approval.fa;
                else
                    locked = 0;
                end
            end
        case {'norm', 'brainshift'}
            try % Field might not exist.
                locked = json.approval;
            catch
                locked = 0;
            end
        otherwise
            locked = 0;
    end
else
    locked = 0;
end
