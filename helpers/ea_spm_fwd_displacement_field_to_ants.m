function [] = ea_spm_fwd_displacement_field_to_ants(in_spm_field, out_ants_field)

n = load_untouch_nii(in_spm_field);
s = double(n.hdr.dime.dim(2:4));

out = double(n.img);
slope = double(n.hdr.dime.scl_slope);
intercept = double(n.hdr.dime.scl_inter);
if isfinite(slope) && slope ~= 0
    if ~isfinite(intercept)
        intercept = 0;
    end
    out = out .* slope + intercept;
end

% Subtract 1-based voxel-to-RAS coordinates to convert deformation to displacement
A = ea_get_affine(in_spm_field);
x = (1:s(1))';
y = 1:s(2);
z = reshape(1:s(3), 1, 1, []);
for d = 1:3
    out(:,:,:,1,d) = out(:,:,:,1,d) - (A(d,1)*x + A(d,2)*y + A(d,3)*z + A(d,4));
end

% RAS -> LPS displacement vector
out(:,:,:,1,1:2) = -out(:,:,:,1,1:2);
n.img = single(out);

n.hdr.dime.dim = int16([5, s, 1, 3, 1, 1]);
n.hdr.dime.pixdim(5:8) = 0;
n.hdr.dime.datatype = 16; % FLOAT32
n.hdr.dime.bitpix = 32;
n.hdr.dime.scl_slope = 1;
n.hdr.dime.scl_inter = 0;
n.hdr.dime.intent_code = 1007; % NIFTI_INTENT_VECTOR
n.hdr.dime.xyzt_units = 2;
n.hdr.hist.descrip = '';

nii_out = regexprep(out_ants_field, '\.gz$', '');
save_untouch_nii(n, nii_out);
if endsWith(out_ants_field, '.gz')
    gzip(nii_out);
    delete(nii_out);
end

end