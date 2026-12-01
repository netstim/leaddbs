function ea_checkspm

if isdeployed
    return;
end

persistent checkedSpmDir

spmPath = which('spm');
if isempty(spmPath)
    ea_error('SPM seems not installed. Please install SPM and add it to the MATLAB path before using Lead-DBS.');
end
spmDir = fileparts(spmPath);

if strcmp(checkedSpmDir, spmDir)
    return;
end

baseTargets = {
    fullfile(spmDir, 'config', 'spm_cfg_deformations.m')
    fullfile(spmDir, 'config', 'spm_cfg_norm.m')
    fullfile(spmDir, 'toolbox', 'Shoot', 'tbx_cfg_shoot.m')
};
flagFile = fullfile(ea_prefsdir, 'SPMPatched.json');

% Fast-path: if this SPM folder was already verified & patched and has MEX binaries
if isfile(flagFile) && isfile(fullfile(spmDir, ['spm_bsplinc.', mexext]))
    try
        flag = jsondecode(fileread(flagFile));
        if isfield(flag, 'pathedFile') && all(ismember(baseTargets, flag.pathedFile)) && all(isfile(flag.pathedFile))
            checkedSpmDir = spmDir;
            return;
        end
    catch
    end
end

try
    ver = spm('version');
catch
    ea_error('SPM seems not installed. Please install SPM and add it to the MATLAB path before using Lead-DBS.');
end

if startsWith(ver, 'SPM12')
    verNumber = regexp(ver, '(?<=SPM12 \()(\d+)(?=\))', 'match', 'once');
    if ~isempty(verNumber) % Will be empty when using dev version of SPM
        if str2double(verNumber)<6906 % Old version of SPM detected
            msgbox('Some functions (such as SPM SHOOT and DARTEL) may not be available using your SPM version. Please upgrade SPM12 to at least revision 6906 (or simply update to newest release).');
        end
    end

    try
        spm_check_installation('basic'); % have SPM check its path and binaries and give proper warnings and hints to the user if something is not good
    catch ME
        if strcmp(computer('arch'), 'maca64') && contains(ME.message, 'MEX files')
            % Add maca64 MEX files from upstream
            ea_cprintf('CmdWinWarnings', 'Adding missing maca64 MEX files for SPM12...\n');
            unzip(fullfile(ea_getearoot, 'ext_libs', 'spm', 'spm_mexmaca64.zip'), spmDir);
        else
            rethrow(ME);
        end
    end
end

% Patch SPM cfg files
SPMPatched = 0;
targets = baseTargets;
if startsWith(ver, 'SPM12')
    targets{end+1} = fullfile(spmDir, 'spm_platform.m');
end
if isfile(flagFile)
    try
        flag = jsondecode(fileread(flagFile));
        if isfield(flag, 'pathedFile') && all(ismember(targets, flag.pathedFile))
            SPMPatched = 1;
        end
    catch
    end
end

if ~SPMPatched
    ea_patch_spm;
    ea_cprintf('CmdWinWarnings', 'Patched SPM cfg files for use in LeadDBS.\n')
end

checkedSpmDir = spmDir;