function ea_perform_ft_proxy(options)
% function ea_ft_mesotracking_reisert
% function ea_ft_deterministictracking_kroon
% function ea_ft_globaltracking_reisert
% function ea_ft_gqi_yeh

eval([options.lc.struc.ft.method,'(options)']); % triggers the fibertracking function and passes the options struct to it.

% BIDS: Save method log in connectomics/log/ as JSON
directory = [options.root, options.patientname, filesep];
logDir = fullfile(directory, 'connectomics', 'log');
if ~isfolder(logDir)
    mkdir(logDir);
end

if isfield(options, 'subj') && isfield(options.subj, 'subjId') && ~isempty(options.subj.subjId)
    subjId = options.subj.subjId;
else
    subjId = regexprep(options.patientname, '^sub-', '');
end
ftLogFile = fullfile(logDir, ['sub-', subjId, '_desc-ftmethod.json']);
ftLog = struct('method', options.lc.struc.ft.method);
savejson('', ftLog, ftLogFile);
