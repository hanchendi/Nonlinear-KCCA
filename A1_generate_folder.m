clear
clc

addpath('D:\08\Simudata_Han\NIfTI_20140122');
addpath('D:\08\Simudata_Han\spm12-master-2');
addpath('D:\08\Simudata_Han');
tdim = 390;TR =0.72;img_idx = 401:(tdim+400);
realdatadir = '\\research7\d\HCP\HCP_test1_unzipped';

dic_name=dir('\\Research7\d\HCP\HCP_test1_unzipped');
dic_name=dic_name(3:89);
for i=1:87

    y=dic_name(i);
    y_name=y.name;
    yourFolder=['D:\01\HCP\data\',y_name];
    if ~exist(yourFolder, 'dir')
       mkdir(yourFolder)
    end

    fMRIdatanii = load_untouch_nii([realdatadir,'\',y_name,'\WM_fMRI\tfMRI_WM_LR.nii.gz'],1:390);
    load([realdatadir,'\',y_name,'\WM_fMRI\s0tfMRI_WM_LR.mat'],'X_tgtlure');
    t_design=length(X_tgtlure(:,1));
    X_tgtlure=X_tgtlure(t_design-389:t_design,:);

    fMRIdatanii=fMRIdatanii.img;
    fMRIdatanii=permute(fMRIdatanii,[4,1,2,3]);
    save(['D:\01\HCP\data\',y_name,'\raw_data.mat'],'fMRIdatanii','X_tgtlure','-v7.3')
    disp(i)
end

save D:\01\HCP\data_dic_name.mat dic_name