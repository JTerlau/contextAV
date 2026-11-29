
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







% %% --- File paths ---
% %md_file       = '/Volumes/jterlau/iEEG_contextA_V/allParcels-MD-HE197.nii';
% md_file       = '/Volumes/jterlau/iEEG_contextA_V/MDnetwork.nii';
% schaefer_file = '/Volumes/jterlau/iEEG_contextA_V/Schaefer2018_400Parcels_17Networks_order_FSLMNI152_1mm.nii';
% schaefer_txt  = '/Volumes/jterlau/iEEG_contextA_V/Schaefer2018_400Parcels_17Networks_order.txt';
% 
% dist_thresh = 5;  % mm (= voxels for 1mm isotropic)
% 
% %% --- Load MD atlas (source: https://www.evlab.mit.edu/resources-all/download-parcels)---
% %nii_md  = ft_read_mri(md_file);
% vol_md  = double(nii_md.anatomy) > 0;  % binary mask
% invT_md = inv(nii_md.transform);
% 
% %% --- Load Schaefer atlas and build binary masks ---
% %nii_sch  = ft_read_mri(schaefer_file);
% vol_sch  = double(nii_sch.anatomy);
% invT_sch = inv(nii_sch.transform);
% 
% % load parcel labels
% fid          = fopen(schaefer_txt);
% labels       = textscan(fid, '%d %s %d %d %d %d', 'Delimiter', '\t');
% fclose(fid);
% parcel_idx   = double(labels{1});
% parcel_names = labels{2};
% sal_parcels  = parcel_idx(contains(parcel_names, 'SalVentAttn'));
% sm_parcels = parcel_idx(contains(parcel_names, 'salt'));
% 
% % binary masks from Schaefer — same format as vol_md
% vol_sal  = ismember(vol_sch, sal_parcels);   % logical 3D array
% vol_sm = ismember(vol_sch, sm_parcels);  % logical 3D array
% 
% % get voxel sizes from transforms
% vox_size_md  = sqrt(sum(nii_md.transform(1:3,1:3).^2));   % should be [2 2 2]
% vox_size_sch = sqrt(sum(nii_sch.transform(1:3,1:3).^2));  % should be [1 1 1]
% 
% %% --- Precompute non-zero voxel positions for each network ---
% % MD
% [vx,vy,vz] = ind2sub(size(vol_md),   find(vol_md));
% md_vox     = [vx, vy, vz];
% 
% % sal
% [vx,vy,vz] = ind2sub(size(vol_sal),  find(vol_sal));
% sal_vox    = [vx, vy, vz];
% 
% % sm
% [vx,vy,vz] = ind2sub(size(vol_sm), find(vol_sm));
% sm_vox   = [vx, vy, vz];
% 
% %% --- Transform MNI -> voxel space ---
% nElec   = size(elec_mni, 1);
% elec_h  = [elec_mni, ones(nElec, 1)]';
% 
% vox_md  = (invT_md  * elec_h)';  vox_md  = vox_md(:,  1:3);
% vox_sch = (invT_sch * elec_h)';  vox_sch = vox_sch(:, 1:3);
% 
% %% --- Assign each electrode to nearest network voxel ---
% md_inside   = false(nElec, 1);
% sal_inside  = false(nElec, 1);
% sm_inside = false(nElec, 1);
% md_dist     = nan(nElec, 1);
% sal_dist    = nan(nElec, 1);
% sm_dist   = nan(nElec, 1);
% 
% for i = 1:nElec
%     % distance in voxels * voxel size = distance in mm
%     d_md   = sqrt(min(sum((md_vox   - vox_md(i,:)).^2,  2))) * vox_size_md(1);
%     d_sal  = sqrt(min(sum((sal_vox  - vox_sch(i,:)).^2, 2))) * vox_size_sch(1);
%     d_sm = sqrt(min(sum((sm_vox - vox_sch(i,:)).^2, 2))) * vox_size_sch(1);
% 
%     md_inside(i)   = d_md   <= dist_thresh;  % dist_thresh in mm
%     sal_inside(i)  = d_sal  <= dist_thresh;
%     sm_inside(i) = d_sm <= dist_thresh;
% end
% 
% %% --- Output ---
% result.md.inside   = md_inside;
% result.md.dist     = md_dist;
% result.sal.inside  = sal_inside;
% result.sal.dist    = sal_dist;
% result.sm.inside = sm_inside;
% result.sm.dist   = sm_dist;

% function result = electrodes_in_md(elec_mni)
% % mask_file : string, path to NIfTI (MD mask or atlas)
% % elec_mni  : Nx3 matrix of MNI coordinates [x y z]
% %
% % result: struct with fields:
% %   .inside  (Nx1 logical)
% %   .value   (Nx1 voxel values)
% %   .voxel   (Nx3 voxel indices)
% 
% 
%     % --- Load NIfTI ---
%     mask_file = '/Users/jonasterlau/Downloads/MDnetwork.nii';
% 
%     nii = ft_read_mri(mask_file);
% 
%     % ensure double for computation
%     vol = double(nii.anatomy);
% 
%     % inverse affine (MNI -> voxel)
%     invT = inv(nii.transform);
% 
%     nElec = size(elec_mni,1);
% 
%     inside = false(nElec,1);
%     values = nan(nElec,1);
%     voxels = nan(nElec,3);
% 
%     for i = 1:nElec
% 
%         % --- MNI -> voxel ---
%         v = ft_warp_apply(invT, elec_mni(i,:));
% 
%         % round to nearest voxel index
%         v = round(v);
% 
%         voxels(i,:) = v;
% 
%         % check bounds
%         if all(v >= 1) && ...
%            v(1) <= size(vol,1) && ...
%            v(2) <= size(vol,2) && ...
%            v(3) <= size(vol,3)
% 
%             val = vol(v(1), v(2), v(3));
%             values(i) = val;
% 
%             % --- MD decision ---
%             inside(i) = val > 0;   % works for binary & thresholded maps
%         end
%     end
% 
%     % output
%     result.inside = inside;
%     result.value  = values;
%     result.voxel  = voxels;
% end