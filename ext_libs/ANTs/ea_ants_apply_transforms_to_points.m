function pointsw = ea_ants_apply_transforms_to_points(points, transform, useinverse)
% Wrapper for antsApplyTransformsToPoints used for both linear
% transformation and non-linear transformation

arguments
    points       {mustBeNumeric}                   % N*3 Input coordinates
    transform    {mustBeText}                      % Transform or Lead-DBS patient folder
    useinverse   {mustBeNumericOrLogical} = false  % Use inverse transform or not
end

if size(points,2) ~= 3
    ea_error('Input must have the size of N*3!', showdlg=0, simpleStack=1);
end

if isfolder(transform)
    options = ea_getptopts(transform);

    json = loadjson(options.subj.norm.log.method);
    if contains(json.method, 'affine', 'IgnoreCase', true)
        % Three-step affine normalization (Schonecker 2009) used
        warpSuffix = 'ants.mat';
    else
        warpSuffix = 'ants.nii.gz';
    end

    if useinverse
        transform = [options.subj.norm.transform.inverseBaseName, warpSuffix];
    else
        transform = [options.subj.norm.transform.forwardBaseName, warpSuffix];
    end

    useinverse = 0;
end

if ~isfile(transform)
    ea_error('Transformation not found!', showdlg=0, simpleStack=1);
else
    tstring = [' --transform [', ea_path_helper(transform), ',', num2str(useinverse), ']']; % [transformFileName,useInverse]
end

ea_libs_helper;

basedir = [fileparts(mfilename('fullpath')), filesep];

applyTransformsToPoints = ea_getExec([basedir, 'antsApplyTransformsToPoints'], escapePath = 1);

uuid = ea_generate_uuid;

input_file = [tempdir, 'tmpin_', uuid, '.mha'];
output_file = [tempdir, 'tmpout_', uuid, '.mha'];

cmd = [applyTransformsToPoints, ...
    ' --dimensionality 3' ...   % dimensionality
    ' --precision 0' ...    % single precision
    ' --compress-output 0' ... % write uncompressed mha for fast I/O
    ' --input ',  ea_path_helper(input_file) ...  % input 2D binary mha file (N x 3)
    ' --output ', ea_path_helper(output_file) ...    % warped output mha file
    tstring];

if isa(points, 'single')
    outType = 'single';
else
    outType = 'double';
end

ea_writemha(input_file, points);

ea_runcmd(cmd);

pointsw = ea_readmha(output_file, outType);

ea_delete(input_file);
ea_delete(output_file)


function ea_writemha(pth, input)
fid = fopen(pth, 'wb');
if fid < 0
    ea_error(['Cannot open file for writing at ', pth, '.']);
end
cleaner = onCleanup(@() fclose(fid));

fprintf(fid, 'ObjectType = Image\n');
fprintf(fid, 'NDims = 2\n');
fprintf(fid, 'BinaryData = True\n');
fprintf(fid, 'BinaryDataByteOrderMSB = False\n');
fprintf(fid, 'CompressedData = False\n');
fprintf(fid, 'DimSize = %d %d\n', size(input, 1), size(input, 2));
fprintf(fid, 'ElementType = MET_FLOAT\n');
fprintf(fid, 'ElementDataFile = LOCAL\n');
fwrite(fid, single(input), 'single', 'ieee-le');


function coord = ea_readmha(pth, outType)
fid = fopen(pth, 'rb');
if fid < 0
    ea_error(['Cannot open file for reading at ', pth, '.']);
end
cleaner = onCleanup(@() fclose(fid));

dimSize = [];
isCompressed = false;
isMSB = false;
elemType = 'MET_FLOAT';

while true
    line = fgetl(fid);
    if ~ischar(line)
        ea_error(['Unexpected end of header in ', pth, '.']);
    end
    tokens = regexp(strtrim(line), '^([^=]+?)\s*=\s*(.*)$', 'tokens', 'once');
    if isempty(tokens)
        continue;
    end
    key = tokens{1};
    val = tokens{2};
    switch key
        case 'DimSize'
            dimSize = sscanf(val, '%d')';
        case 'CompressedData'
            isCompressed = strcmpi(val, 'True');
        case 'BinaryDataByteOrderMSB'
            isMSB = strcmpi(val, 'True');
        case 'ElementType'
            elemType = val;
        case 'ElementDataFile'
            break;
    end
end

switch elemType
    case 'MET_FLOAT'
        matlabType = 'single';
    case 'MET_DOUBLE'
        matlabType = 'double';
    otherwise
        ea_error(['Unsupported MHA ElementType: ', elemType]);
end

if isCompressed
    ea_error(['Compressed MHA output is not supported: ', pth]);
end

machineFmt = 'ieee-le';
if isMSB
    machineFmt = 'ieee-be';
end

coord = fread(fid, dimSize, [matlabType, '=>', outType], 0, machineFmt);
coord = coord(:, 1:3);
