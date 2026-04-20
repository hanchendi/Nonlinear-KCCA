clear
clc

addpath('C:\KCCA\P_functions\3D')
addpath('C:\KCCA\P_functions\Other')
load('F_orig.mat')
load('data_dic_name.mat')

for sub_idx=1:87
    
    load(['C:\KCCA\P3_HCP\data\',dic_name(sub_idx).name,'\filter_data_Y.mat'],'mask_signal','Y')
    load(['C:\KCCA\P3_HCP\data\',dic_name(sub_idx).name,'\X_transform.mat'],'X_eff')
    load(['C:\KCCA\P3_HCP\data\',dic_name(sub_idx).name,'\data_T1.mat'],'c1T1')

    [Alpha] = Compute_single_voxel(Y,F_orig,mask_signal,X_eff);
    [TPR_gr,FPR_gr,AUC_gr,AUC01_gr] = Compute_ROC_gr(Alpha,mask_signal,c1T1);

    [Y_ch]=Voxel_shuffle_inverse(Y,Alpha,mask_signal);
    [Alpha_ch] = Compute_single_voxel(Y_ch,F_orig,mask_signal,X_eff);
    [TPR_ch,FPR_ch,AUC_ch,AUC01_ch]=Compute_ROC_ch(Alpha,Alpha_ch,mask_signal);

    [Y_ch_small]=Voxel_shuffle_inverse_small(Y,Alpha,mask_signal);
    [Alpha_ch_small] = Compute_single_voxel(Y_ch_small,F_orig,mask_signal,X_eff);
    [TPR_ch_small,FPR_ch_small,AUC_ch_small,AUC01_ch_small]=Compute_ROC_ch(Alpha,Alpha_ch_small,mask_signal);

    save([pwd,'\result_sv\Single_Voxel_Smoothing_',num2str(sub_idx),'.mat'],...
    'Alpha',...
    'Alpha_ch','TPR_ch','FPR_ch','AUC_ch','AUC01_ch',...
    'Alpha_ch_small','TPR_ch_small','FPR_ch_small','AUC_ch_small','AUC01_ch_small',...
    'TPR_gr','FPR_gr','AUC_gr','AUC01_gr');
end