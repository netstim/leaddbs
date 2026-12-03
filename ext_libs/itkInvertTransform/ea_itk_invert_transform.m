function ea_itk_invert_transform(input_transform, reference_volume, output_transform, opts)
% Invert a 3D ITK transform onto a reference volume grid using itkInvertTransform
%
%   ea_itk_invert_transform(input_transform, reference_volume, output_transform)
%   ea_itk_invert_transform(..., double=false, tolerance=1e-3, maxIter=500, threads=0, verbose=false)

arguments
    input_transform   {mustBeTextScalar}
    reference_volume  {mustBeTextScalar}
    output_transform  {mustBeTextScalar}
    opts.double       {mustBeNumericOrLogical} = false
    opts.tolerance    (1,1) double {mustBePositive} = 1e-3
    opts.maxIter      (1,1) double {mustBeInteger, mustBePositive} = 500
    opts.threads      (1,1) double {mustBeInteger, mustBeNonnegative} = 0
    opts.verbose      {mustBeNumericOrLogical} = false
end

binDir = fileparts(mfilename('fullpath'));
invertExec = ea_getExec(fullfile(binDir, 'itkInvertTransform'), escapePath=true);

cmd = {invertExec, ...
       '-i', ea_path_helper(char(input_transform)), ...
       '-r', ea_path_helper(char(reference_volume)), ...
       '-o', ea_path_helper(char(output_transform)), ...
       '--tolerance', num2str(opts.tolerance, '%.12g'), ...
       '--max-iter', num2str(opts.maxIter), ...
       '--threads', num2str(opts.threads)};

if opts.double
    cmd{end+1} = '--double';
else
    cmd{end+1} = '--float';
end

if opts.verbose
    cmd{end+1} = '-v';
end

status = ea_runcmd(cmd);
if status ~= 0
    ea_error('Failed to invert the transformation!', showdlg=false, simpleStack=true);
end

end
