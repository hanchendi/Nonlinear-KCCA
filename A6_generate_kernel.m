clear
clc

xres=91;
yres=109;
zres=91;
tdim=390;
Q=xres*yres*zres;
load('D:\03\HCP\data_dic_name.mat')
load('F_gather.mat')

for sub_idx=64:87
    
    load(['D:\03\HCP\data\',dic_name(sub_idx).name,'\filter_data_Y.mat'],'YA')
    
    Ky_linear=zeros(tdim,tdim);
    Ky_s=zeros(tdim,tdim);
    M_inverse=zeros(7*Q,tdim);
    for i=1:7
        YAs=YA{i};
        Ky_linear=Ky_linear+YAs*YAs';
        Ky_s=Ky_s+YAs.^2*ones(Q,tdim)-2*YAs*YAs'+ones(tdim,Q)*(YAs').^2;  
    end
    norm_Ky_linear=mean(mean(abs(Ky_linear)));
    norm_Ky_s=mean(mean(abs(Ky_s)));
    Ky_linear = Ky_linear/mean(mean(abs(Ky_linear)));
    Ky_s = Ky_s/mean(mean(abs(Ky_s)));
    
    for i=1:7
        M_inverse((i-1)*Q+1:i*Q,:)=YA{i}'*pinv(Ky_linear);
    end

    save(['D:\03\HCP\data\',dic_name(sub_idx).name,'\kernel_data_Y.mat'],'Ky_linear','Ky_s','norm_Ky_linear','norm_Ky_s','M_inverse','-v7.3')
    disp(sub_idx)
    
end