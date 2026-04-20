clear
clc

addpath('C:\KCCA\P_functions\3D')
addpath('C:\KCCA\P_functions\Other')
load('F_gather.mat')
load('data_dic_name.mat')

Kernel_name={'Linear','Parabolic','Gaussian','Inverse','Bounded_Linear','Square','Tanh','Mixed_Tanh'};
result_dir='C:\KCCA\P3_HCP\result';

for sub_idx=87:-1:49
    
    load(['C:\KCCA\P3_HCP\data\',dic_name(sub_idx).name,'\filter_data_Y.mat'],'mask_signal','Y','YA')
    load(['C:\KCCA\P3_HCP\data\',dic_name(sub_idx).name,'\data_T1.mat'],'c1T1')
    load(['C:\KCCA\P3_HCP\data\',dic_name(sub_idx).name,'\kernel_data_Y.mat'],'Ky_linear','Ky_s','norm_Ky_linear','norm_Ky_s')
    load(['C:\KCCA\P3_HCP\data\',dic_name(sub_idx).name,'\X_transform.mat'],'X_eff')

    for kernel_idx=1:8
        
        cur_kernel=Kernel_name{kernel_idx};
        if strcmp(cur_kernel,'Linear')

            lb=[-1];
            ub=[4];
            N_opt=15;
            options = optimoptions('surrogateopt','MaxFunctionEvaluations'...
                ,N_opt,'Display','iter','PlotFcn',[]);

        elseif strcmp(cur_kernel,'Parabolic')

            lb=[0 -1];
            ub=[1 4];
            N_opt=30;
            options = optimoptions('surrogateopt','MaxFunctionEvaluations'...
                ,N_opt,'Display','iter','PlotFcn',[]);

        elseif strcmp(cur_kernel,'Gaussian')

            lb=[0.1 -1];
            ub=[10 4];
            N_opt=30;
            options = optimoptions('surrogateopt','MaxFunctionEvaluations'...
                ,N_opt,'Display','iter','PlotFcn',[]);

        elseif strcmp(cur_kernel,'Inverse')

            lb=[0.1 -1];
            ub=[10 4];
            N_opt=30;
            options = optimoptions('surrogateopt','MaxFunctionEvaluations'...
                ,N_opt,'Display','iter','PlotFcn',[]);
            

        elseif strcmp(cur_kernel,'Bounded_Linear')

            lb=[0.1 -1];
            ub=[10 4];
            N_opt=30;
            options = optimoptions('surrogateopt','MaxFunctionEvaluations'...
                ,N_opt,'Display','iter','PlotFcn',[]);
        
        elseif strcmp(cur_kernel,'Square')

            lb=[-1];
            ub=[4];
            N_opt=15;
            options = optimoptions('surrogateopt','MaxFunctionEvaluations'...
                ,N_opt,'Display','iter','PlotFcn',[]);

        elseif strcmp(cur_kernel,'Tanh')

            lb = [-1 -1 -1];
            ub = [1 1 4];
            N_opt=60;
            load([result_dir,'\Linear_derivative_',num2str(sub_idx),'.mat'],'parameters');
            x0=[0.001 0 parameters(1)];
            options = optimoptions('surrogateopt','MaxFunctionEvaluations'...
                ,N_opt,'Display','iter','PlotFcn',[],'InitialPoints',x0);

        elseif strcmp(cur_kernel,'Mixed_Tanh')
            
            lb=[-1 -1 -1 -1];
            ub=[1 1 1 4];
            N_opt=200;
            load([result_dir,'\Tanh_derivative_',num2str(sub_idx),'.mat'],'parameters');
            x0=[parameters(1) 0 parameters(2) parameters(3)];
            options = optimoptions('surrogateopt','MaxFunctionEvaluations'...
                ,N_opt,'Display','iter','PlotFcn',[],'InitialPoints',x0);

        else
            disp('Key error')
        end

        flag_final=false;
        input_other={X_eff,F_gather,mask_signal,c1T1,cur_kernel,num2str(sub_idx),flag_final};
        input_kernel={Ky_linear,Ky_s,norm_Ky_linear,norm_Ky_s};
        x = surrogateopt(@(x) Real_Loss_fun_derivative(x,input_kernel,input_other,Y,YA),lb,ub,options);
        
        flag_final=true;
        input_other={X_eff,F_gather,mask_signal,c1T1,cur_kernel,num2str(sub_idx),flag_final};
        Real_Loss_fun_derivative(x,input_kernel,input_other,Y,YA);
        
        disp('Inverse')
        disp([sub_idx,kernel_idx])
    end
end