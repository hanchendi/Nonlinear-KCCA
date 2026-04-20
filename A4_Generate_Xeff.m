clear
clc

load('D:\01\HCP\data_dic_name.mat')

for sub_idx=1:87

    load(['D:\01\HCP\data\',dic_name(sub_idx).name,'\raw_data.mat'],'X_tgtlure')
    X=X_tgtlure;
    X=(X-mean(X))./(std(X)+10*eps);

    C=[1 -1 0];
    % C=C./sqrt(sum(C.^2));

    [X_eff,X_ortho] = ZY_Xeffective(X,C);
    Kx_eff=X_eff*X_eff';
    save(['D:\01\HCP\data\',dic_name(sub_idx).name,'\X_transform.mat'],'X_eff','X_ortho','Kx_eff','C')

end