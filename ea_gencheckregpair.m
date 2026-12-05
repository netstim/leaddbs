function ea_gencheckregpair(moving, fixed, outfn, options)
% Pure-MATLAB checkreg figure generator (replaces FSL slicer -a).
% Reads only the 3 orthogonal mid-slices directly from uncompressed .nii via
% memmapfile (with fallback for .nii.gz), aligns views via NIfTI sform/qform,
% and overlays 2D Canny-style red edges of the fixed image onto moving.
arguments
    moving {mustBeFile} % registered moving image
    fixed {mustBeFile} % fixed image, edge will be generated based on it
    outfn {mustBeTextScalar} % output png file path
    options.preproc {mustBeNumericOrLogical} = true % preprocess the moving image
    options.lbound {mustBeNumeric} = 0.2 % upper-tail percentile for clipping (top 0.2%)
    options.ubound {mustBeNumeric} = 99.7 % lower-tail percentile from top (bottom 0.3%)
end

% 1. Read the 3 oriented orthogonal mid-slices (Sagittal, Coronal, Axial)
[movSlices, movSpacings] = read_oriented_midslices(moving);
[fixSlices, ~]           = read_oriented_midslices(fixed);

% 2. Compute display bounds for moving & robust dynamic range for fixed
if options.preproc
    movBounds = robust_bounds(movSlices, [100 - options.ubound, 100 - options.lbound]);
else
    % CT / brainshift images often have bright skull/electrode outliers
    movBounds = robust_bounds(movSlices, [1, 98.5]);
end
Lbound = movBounds(1);
Ubound = movBounds(2);

fixBounds = robust_bounds(fixSlices, [2, 98]);
fixRange = fixBounds(2) - fixBounds(1);
if fixRange <= 0, fixRange = 1; end

allSp = [movSpacings{:}];
allSp = allSp(isfinite(allSp) & allSp > 0);
if isempty(allSp), targetSp = 1; else, targetSp = min(allSp); end

% 3. Render each view panel (grayscale moving + red fixed contours)
panels  = cell(1, 3);
heights = zeros(1, 3);
widths  = zeros(1, 3);

for k = 1:3
    mImg = movSlices{k};  mImg(~isfinite(mImg)) = 0;
    fImg = fixSlices{k};  fImg(~isfinite(fImg)) = 0;

    % Resample moving slice to isotropic physical aspect ratio if anisotropic
    mSp = movSpacings{k};
    if all(isfinite(mSp) & mSp > 0) && any(abs(mSp - targetSp) / targetSp > 1e-3)
        mImg = resize_bilinear(mImg, max(1, round(size(mImg, 1) * mSp(1) / targetSp)), ...
                                     max(1, round(size(mImg, 2) * mSp(2) / targetSp)));
    end

    % Match fixed slice size to moving slice size when grids differ
    if ~isequal(size(fImg), size(mImg))
        fImg = resize_bilinear(fImg, size(mImg, 1), size(mImg, 2));
    end

    % Normalize moving slice to [0, 1]
    if Ubound > Lbound
        mNorm = min(max((mImg - Lbound) ./ (Ubound - Lbound), 0), 1);
    else
        mNorm = zeros(size(mImg));
    end

    % For preproc=0 (CT / brainshift), apply gentle S-curve for ventricle/tissue contrast
    if ~options.preproc
        sGain = 1.2;
        mNorm = 0.5 * (1 + tanh(sGain * (mNorm - 0.5)) / tanh(sGain * 0.5));
    end

    edgeMask = detect_edges_2d(fImg, fixRange, options.preproc);

    r = mNorm;  g = mNorm;  b = mNorm;
    r(edgeMask) = 1;  g(edgeMask) = 0;  b(edgeMask) = 0;

    panels{k}  = uint8(round(cat(3, r, g, b) * 255));
    heights(k) = size(mImg, 1);
    widths(k)  = size(mImg, 2);
end

% 4. Compose vertically centered Sagittal | Coronal | Axial strip (matches slicer -a)
outH = max(heights);
canvas = zeros(outH, sum(widths), 3, 'uint8');
col = 1;
for k = 1:3
    rowStart = floor((outH - heights(k)) / 2) + 1;
    canvas(rowStart:rowStart+heights(k)-1, col:col+widths(k)-1, :) = panels{k};
    col = col + widths(k);
end

basedir = fileparts(outfn);
if ~isempty(basedir) && ~exist(basedir, 'dir')
    mkdir(basedir);
end
imwrite(canvas, outfn);
end


function [slices, spacings] = read_oriented_midslices(niiPath)
% Read 3 orthogonal mid-slices oriented to FSL slicer radiological convention:
%   Sagittal: Superior up, Anterior right
%   Coronal:  Superior up, Right left
%   Axial:    Anterior up, Right left

% Fast path: read 348-byte NIfTI-1 header in one call & memmap only 3 slices
% (avoids ea_load_nii_hdr's ~0.65s overhead and never copies full 3D volume)
mm = [];
swapBytes = false;
if ~endsWith(niiPath, '.gz', 'IgnoreCase', true)
    [h, ok] = read_nifti1_hdr_fast(niiPath);
    if ok
        mm = memmapfile(niiPath, 'Offset', round(h.vox_offset), ...
            'Format', {h.cls, h.dims, 'img'}, 'Repeat', 1, 'Writable', false);
        swapBytes = h.swapBytes;
    end
end

% Fallback path (.nii.gz, Analyze/hdr+img, or uncommon datatypes)
if isempty(mm)
    nii = ea_load_untouch_nii(niiPath);
    h = parse_ea_hdr(nii.hdr);
    vol = nii.img(:, :, :, 1);
end

dims   = h.dims;
pixdim = h.pixdim;
slope  = h.scl_slope;
inter  = h.scl_inter;

% Map voxel axes to world [R=1, A=2, S=3] using sform > qform > RAS identity
[ax, sgn] = axes_from_linear(h.R);
midIdx = floor(dims / 2) + 1;

% View table: {fixedWorldAxis, topWorldAxis, topSign, rightWorldAxis, rightSign}
% World axes: 1=R (L->R), 2=A (P->A), 3=S (I->S)
viewSpec = [ ...
    1, 3, +1, 2, +1; ... % Sagittal: fix R, S up, A right
    2, 3, +1, 1, -1; ... % Coronal:  fix A, S up, R left
    3, 2, +1, 1, -1];    % Axial:    fix S, A up, R left

slices   = cell(1, 3);
spacings = cell(1, 3);
for k = 1:3
    fixV = ax(viewSpec(k, 1));
    rowV = ax(viewSpec(k, 2));  rowSgn = sgn(viewSpec(k, 2));  rowTop = viewSpec(k, 3);
    colV = ax(viewSpec(k, 4));  colSgn = sgn(viewSpec(k, 4));  colRgt = viewSpec(k, 5);

    if ~isempty(mm)
        raw = extract_memmap_slice(mm, fixV, midIdx(fixV));
        if swapBytes, raw = swapbytes(raw); end
    else
        raw = extract_axis_slice(vol, fixV, midIdx(fixV));
    end
    sl = double(raw) * slope + inter;

    % Align 2D slice axes so rows=rowV (top=rowTop) and cols=colV (right=colRgt)
    remAxes = setdiff([1 2 3], fixV);
    if remAxes(1) ~= rowV
        sl = sl.';
    end
    if rowSgn == rowTop, sl = flipud(sl); end
    if colSgn ~= colRgt, sl = fliplr(sl); end

    slices{k}   = sl;
    spacings{k} = [pixdim(rowV), pixdim(colV)];
end
end


function cls = nifti_datatype_to_class(datatype)
switch datatype
    case 2,   cls = 'uint8';
    case 4,   cls = 'int16';
    case 8,   cls = 'int32';
    case 16,  cls = 'single';
    case 64,  cls = 'double';
    case 256, cls = 'int8';
    case 512, cls = 'uint16';
    case 768, cls = 'uint32';
    otherwise, cls = '';
end
end


function sl = extract_memmap_slice(mm, fixedAxis, idx)
switch fixedAxis
    case 1, sl = squeeze(mm.Data.img(idx, :, :));
    case 2, sl = squeeze(mm.Data.img(:, idx, :));
    case 3, sl = squeeze(mm.Data.img(:, :, idx));
end
end


function sl = extract_axis_slice(vol, fixedAxis, idx)
switch fixedAxis
    case 1, sl = squeeze(vol(idx, :, :));
    case 2, sl = squeeze(vol(:, idx, :));
    case 3, sl = squeeze(vol(:, :, idx));
end
end


function [h, ok] = read_nifti1_hdr_fast(niiPath)
% Decode NIfTI-1 348-byte header in a single read via typecast (<1 ms).
h = struct();  ok = false;
fid = fopen(niiPath, 'r');
if fid < 0, return; end
raw = fread(fid, 348, '*uint8');
fclose(fid);
if numel(raw) < 348, return; end

% Verify single-file NIfTI-1 magic ("n+1") and endianness
if ~strcmp(char(raw(345:347)).', 'n+1'), return; end
hdrSize = typecast(raw(1:4), 'int32');
swap = (hdrSize ~= 348);
if swap && swapbytes(hdrSize) ~= 348, return; end

rd = @(off, len, tp) maybe_swap(typecast(raw(off+1:off+len), tp), swap);

dim        = double(rd(40, 16, 'int16'));
datatype   = double(rd(70, 2, 'int16'));
pixdimAll  = double(rd(76, 32, 'single'));
voxOffset  = double(rd(108, 4, 'single'));
sclSlope   = double(rd(112, 4, 'single'));
sclInter   = double(rd(116, 4, 'single'));
qformCode  = double(rd(252, 2, 'int16'));
sformCode  = double(rd(254, 2, 'int16'));
quatern    = double(rd(256, 12, 'single'));
srows      = double(rd(280, 48, 'single'));

cls = nifti_datatype_to_class(datatype);
dims = dim(2:4).';
if isempty(cls) || any(dims < 1), return; end

pixdim = abs(pixdimAll(2:4)).';
qfac = pixdimAll(1);  if qfac ~= -1, qfac = 1; end
if voxOffset < 348, voxOffset = 352; end
if sclSlope == 0 || isnan(sclSlope), sclSlope = 1; end
if isnan(sclInter), sclInter = 0; end

h.dims       = dims;
h.pixdim     = pixdim;
h.vox_offset = voxOffset;
h.scl_slope  = sclSlope;
h.scl_inter  = sclInter;
h.cls        = cls;
h.swapBytes  = swap;
h.R          = build_linear_matrix(sformCode, reshape(srows, 4, 3).', qformCode, quatern, pixdim, qfac);
ok = true;
end


function v = maybe_swap(v, doSwap)
if doSwap, v = swapbytes(v); end
end


function h = parse_ea_hdr(eh)
pixdim = abs(double(eh.dime.pixdim(2:4)));
qfac = double(eh.dime.pixdim(1));  if qfac ~= -1, qfac = 1; end
slope = double(eh.dime.scl_slope); if slope == 0 || isnan(slope), slope = 1; end
inter = double(eh.dime.scl_inter); if isnan(inter), inter = 0; end

sformCode = 0;  srows = zeros(3, 4);
if isfield(eh.hist, 'sform_code')
    sformCode = double(eh.hist.sform_code);
    srows = double([eh.hist.srow_x; eh.hist.srow_y; eh.hist.srow_z]);
end
qformCode = 0;  quatern = [0 0 0];
if isfield(eh.hist, 'qform_code')
    qformCode = double(eh.hist.qform_code);
    quatern = double([eh.hist.quatern_b, eh.hist.quatern_c, eh.hist.quatern_d]);
end

h.dims      = double(eh.dime.dim(2:4));
h.pixdim    = pixdim;
h.scl_slope = slope;
h.scl_inter = inter;
h.R         = build_linear_matrix(sformCode, srows, qformCode, quatern, pixdim, qfac);
end


function R = build_linear_matrix(sformCode, srows, qformCode, quatern, pixdim, qfac)
if sformCode > 0
    R = srows(:, 1:3);
elseif qformCode > 0
    b = quatern(1);  c = quatern(2);  d = quatern(3);
    a = sqrt(max(0, 1.0 - (b*b + c*c + d*d)));
    Q = [a*a + b*b - c*c - d*d, 2*(b*c - a*d),         2*(b*d + a*c); ...
         2*(b*c + a*d),         a*a + c*c - b*b - d*d, 2*(c*d - a*b); ...
         2*(b*d - a*c),         2*(c*d + a*b),         a*a + d*d - b*b - c*c];
    R = Q * diag([pixdim(1), pixdim(2), qfac * pixdim(3)]);
else
    R = diag(pixdim);
end
end


function [ax, sgn] = axes_from_linear(R)
% Map voxel axes (1,2,3) bijectively to closest world axes [R=1, A=2, S=3]
norms = sqrt(sum(R.^2, 1));
norms(norms == 0) = 1;
D = R ./ norms;

perms6 = [1 2 3; 1 3 2; 2 1 3; 2 3 1; 3 1 2; 3 2 1];
scores = arrayfun(@(i) abs(D(1, perms6(i,1))) + abs(D(2, perms6(i,2))) + abs(D(3, perms6(i,3))), 1:6);
[~, bestIdx] = max(scores);
ax = perms6(bestIdx, :);

sgn = [sign(D(1, ax(1))), sign(D(2, ax(2))), sign(D(3, ax(3)))];
sgn(sgn == 0) = 1;
end


function bounds = robust_bounds(slices, pcts)
vals = [slices{1}(:); slices{2}(:); slices{3}(:)];
vals = vals(isfinite(vals) & vals ~= 0);
if isempty(vals)
    bounds = [0, 1];
    return;
end
bounds = prctile_fast(vals, pcts);
if bounds(2) <= bounds(1)
    bounds = [min(vals), max(vals)];
end
end


function q = prctile_fast(v, pcts)
v = sort(v);
n = numel(v);
idx = max(1, min(n, round(n * pcts / 100)));
q = v(idx);
end


function out = resize_bilinear(img, newH, newW)
[H, W] = size(img);
[Xq, Yq] = meshgrid(linspace(1, W, newW), linspace(1, H, newH));
out = interp2(img, Xq, Yq, 'linear');
end


function mask = detect_edges_2d(img, valRange, isFullBrain)
% Adaptive main-contour 2D edge detector (pure MATLAB, zero toolbox deps):
% 1) Separable Gaussian smoothing + Sobel gradient + 4-direction NMS
% 2) Single-pass 8-connected BFS on weak ridges: keeps components that
%    contain at least one strong seed (hysteresis) and length >= minLen
if isFullBrain
    sigma = 1.1;
else
    sigma = 1.35;
end
rad = ceil(3 * sigma);
g1 = exp(-((-rad:rad).^2) / (2 * sigma^2));
g1 = g1 / sum(g1);

sm = conv2(g1, g1.', img, 'same') ./ valRange;
kx = [-1 0 1; -2 0 2; -1 0 1] / 4;
gx = conv2(sm, kx, 'same');
gy = conv2(sm, kx.', 'same');
mag = hypot(gx, gy);

[H, W] = size(mag);
if H < 3 || W < 3
    mask = false(H, W);
    return;
end

ang = mod(atan2(gy, gx) * (180 / pi), 180);
mC = mag(2:end-1, 2:end-1);
aC = ang(2:end-1, 2:end-1);

% Image coordinates: y increases downward, x increases rightward
d0   = (aC < 22.5 | aC >= 157.5) & (mC >= mag(2:end-1, 1:end-2)) & (mC >= mag(2:end-1, 3:end));
d45  = (aC >= 22.5 & aC < 67.5)  & (mC >= mag(1:end-2, 1:end-2)) & (mC >= mag(3:end, 3:end));
d90  = (aC >= 67.5 & aC < 112.5) & (mC >= mag(1:end-2, 2:end-1)) & (mC >= mag(3:end, 2:end-1));
d135 = (aC >= 112.5 & aC < 157.5)& (mC >= mag(1:end-2, 3:end))   & (mC >= mag(3:end, 1:end-2));

nms = zeros(H, W);
nms(2:end-1, 2:end-1) = mC .* (d0 | d45 | d90 | d135);

ridgeVals = nms(nms > 0.015);
if isempty(ridgeVals)
    mask = false(H, W);
    return;
end

if isFullBrain
    hiThresh = max(0.050, prctile_fast(ridgeVals, 65));
    loThresh = max(0.022, hiThresh * 0.40);
    minLen   = max(6, round(0.015 * min(H, W)));
else
    hiThresh = max(0.068, prctile_fast(ridgeVals, 84));
    loThresh = max(0.030, hiThresh * 0.45);
    minLen   = max(14, round(0.050 * min(H, W)));
end

mask = hysteresis_and_filter(nms >= hiThresh, nms >= loThresh, minLen);
end


function out = hysteresis_and_filter(strong, weak, minPixels)
% Single-pass 8-connected BFS over weak ridges: retains connected components
% that contain at least one strong seed and have >= minPixels pixels.
[H, W] = size(weak);
out = false(H, W);
visited = false(H, W);
[rows, cols] = find(strong);
if isempty(rows)
    return;
end

maxQ = nnz(weak);
qR = zeros(maxQ, 1);
qC = zeros(maxQ, 1);
dr = [-1 -1 -1  0  0  1  1  1];
dc = [-1  0  1 -1  1 -1  0  1];

for k = 1:numel(rows)
    r0 = rows(k);
    c0 = cols(k);
    if visited(r0, c0)
        continue;
    end
    visited(r0, c0) = true;
    head = 1;  tail = 1;
    qR(1) = r0;  qC(1) = c0;
    while head <= tail
        r = qR(head);  c = qC(head);
        head = head + 1;
        for d = 1:8
            nr = r + dr(d);  nc = c + dc(d);
            if nr >= 1 && nr <= H && nc >= 1 && nc <= W && weak(nr, nc) && ~visited(nr, nc)
                visited(nr, nc) = true;
                tail = tail + 1;
                qR(tail) = nr;  qC(tail) = nc;
            end
        end
    end
    if tail >= minPixels
        out(qR(1:tail) + (qC(1:tail) - 1) * H) = true;
    end
end
end
