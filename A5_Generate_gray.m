clear
clc

addpath('D:\08\Simudata_Han\NIfTI_20140122');
addpath('D:\08\Simudata_Han\spm12-master-2');
addpath('D:\08\Simudata_Han');

load('D:\01\HCP\data_dic_name.mat')

for sub_idx=1:87
    
    %% T1 background
    x=load_untouch_nii(['\\Research7\d\HCP\HCP_test1_unzipped\',dic_name(sub_idx).name,'\T1\T1w_restore.2.nii.gz'],1);
    T1_3D=x.img;
    T1_3D=T1_3D./max(max(max(T1_3D)));
    size(T1_3D)
    %% segmentation
    load(['\\research7\d\HCP\HCP_test1_unzipped\',dic_name(sub_idx).name,'\rfMRI\rfMRI_REST1_LR.mat'],'c1T1')

    save(['D:\01\HCP\data\',dic_name(sub_idx).name,'\data_T1.mat'],'T1_3D','c1T1')

end