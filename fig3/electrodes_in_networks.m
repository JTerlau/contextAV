
function result = electrodes_in_networks(elec_mni,nii_sch,nii_mdn,thresh)

% elec_mni : Nx3 matrix of MNI coordinates [x y z]
% nii_md   : loaded MD atlas (ft_read_mri output)
% nii_sch  : loaded Schaefer atlas (ft_read_mri output)
% thresh   : distance threshold in mm

schaefer_txt = '/Users/jonasterlau/Documents/iEEG_contextA_V/Schaefer2018_400Parcels_17Networks_order.txt';
dist_thresh  = thresh;  % mm
thresh_vox = dist_thresh / 2;  % 5mm / 2mm per voxel = 2.5 voxels

%% --- Build binary masks ---
vol_mdn  = double(nii_mdn.anatomy) > 0;
vol_sch = double(nii_sch.anatomy);

% verify both atlases are same resolution and dimensions
assert(isequal(size(vol_mdn), size(vol_sch)), 'Atlas dimensions do not match')
vox_size = sqrt(sum(nii_mdn.transform(1:3,1:3).^2));
% fprintf('Voxel size: %.1f x %.1f x %.1f mm\n', vox_size)

% load Schaefer labels
fid          = fopen(schaefer_txt);
labels       = textscan(fid, '%d %s %d %d %d %d', 'Delimiter', '\t');
fclose(fid);
parcel_idx   = double(labels{1});
parcel_names = labels{2};

vol_san = ismember(vol_sch, parcel_idx(contains(parcel_names, 'SalVentAttn')));
vol_smn = ismember(vol_sch, parcel_idx(contains(parcel_names, 'SomMot')));
vol_dmn = ismember(vol_sch, parcel_idx(contains(parcel_names, 'Default')));


% Precompute non-zero voxel positions 
[vx,vy,vz] = ind2sub(size(vol_mdn), find(vol_mdn)); mdn_vox = [vx,vy,vz];
[vx,vy,vz] = ind2sub(size(vol_san), find(vol_san)); san_vox = [vx,vy,vz];
[vx,vy,vz] = ind2sub(size(vol_smn), find(vol_smn)); smn_vox = [vx,vy,vz];
[vx,vy,vz] = ind2sub(size(vol_dmn), find(vol_dmn)); dmn_vox = [vx,vy,vz];


% Transform MNI -> voxel space (single transform) 
nElec  = size(elec_mni, 1);
elec_h = [elec_mni, ones(nElec, 1)]';
vox    = (inv(nii_mdn.transform) * elec_h)';  % N x 4 % nii_mdn.transform is identical to nii_sch.transform
vox    = vox(:, 1:3);                         % N x 3

% Assign electrodes 
mdn_dist = nan(nElec, 1);
san_dist = nan(nElec, 1);
smn_dist = nan(nElec, 1);
dmn_dist = nan(nElec, 1);


for i = 1:nElec
    mdn_dist(i) = sqrt(min(sum((mdn_vox - vox(i,:)).^2, 2)));
    san_dist(i) = sqrt(min(sum((san_vox - vox(i,:)).^2, 2)));
    smn_dist(i) = sqrt(min(sum((smn_vox - vox(i,:)).^2, 2)));
    dmn_dist(i) = sqrt(min(sum((dmn_vox - vox(i,:)).^2, 2)));
end


result.mdn.inside  = mdn_dist   <= thresh_vox;
result.mdn.dist    = mdn_dist;
result.san.inside  = san_dist  <= thresh_vox;
result.san.dist    = san_dist;
result.smn.inside  = smn_dist <= thresh_vox;
result.smn.dist    = smn_dist;
result.dmn.inside  = dmn_dist <= thresh_vox;
result.dmn.dist    = dmn_dist;
end




