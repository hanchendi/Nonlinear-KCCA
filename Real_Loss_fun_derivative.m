function [val_optimize]=Real_Loss_fun_derivative(parameters,input_kernel,input_other,Y,YA)

%% Readme
% input_kernel={Ky_linear,Ky_s,norm_Ky_linear,norm_Ky_s}
% input_other={X_eff,F_gather,mask_signal,c1T1,cur_kernel,sub_name,flag_final}

% cur_kernel
% linear: \gamma
% Gaussian: \sigma, \gamma
% Parabolic: b2, \gamma
% Tanh: b, c, \gamma
% Inverse: b2, \gamma
% Linear_r: c, \gamma
% Square: \gamma
% Tanh_com: b1, b2, c, \gamma

% flag_final=false: optimization stage, do not save
% flag_final=true: saving stage

%% Parameters
Ky_linear=input_kernel{1};
Ky_s=input_kernel{2};
norm_Ky_linear=input_kernel{3};
norm_Ky_s=input_kernel{4};

X_eff=input_other{1};
F_gather=input_other{2};
mask_signal=input_other{3};
c1T1=input_other{4};
cur_kernel=input_other{5};
sub_name=input_other{6};
flag_final=input_other{7};

%% NMI parameters
xres=91;
yres=109;
zres=91;
tdim=length(Ky_linear(1,:));
Q=xres*yres*zres;

%% Kx
Kx_eff=X_eff*X_eff';
ker = Kx_eff/mean(mean(abs(Kx_eff)));
mean_ker_row = mean(ker,2);
mean_ker_col = mean(ker,1);
Kx = ker - diag(mean_ker_row)*ones(tdim) - ones(tdim)*diag(mean_ker_col) + mean(mean_ker_row);

%% Ky
if strcmp(cur_kernel,'Linear')

    gamma=10^parameters(1);
    Ky=Ky_linear;

elseif strcmp(cur_kernel,'Parabolic')

    b2=parameters(1);
    gamma=10^parameters(2);
    Ky=(Ky_linear+b2).^2;

elseif strcmp(cur_kernel,'Gaussian')

    sigma2=parameters(1);
    gamma=10^parameters(2);
    Ky=exp(-Ky_s/sigma2);

elseif strcmp(cur_kernel,'Inverse')

    b2=parameters(1);
    gamma=10^parameters(2);
    Ky=1./sqrt(Ky_s+b2);

elseif strcmp(cur_kernel,'Bounded_Linear')

    c=parameters(1);
    gamma=10^parameters(2);
    Ky=Ky_linear;
    mask_derivative=ones(tdim,tdim);
    mask_derivative(find(Ky>=c))=0;
    Ky(find(Ky>c))=c;
    Ky = Ky/mean(mean(abs(Ky)));

elseif strcmp(cur_kernel,'Square')

    gamma=10^parameters(1);
    Ky=Ky_s;

elseif strcmp(cur_kernel,'Tanh')

    b=parameters(1);
    c=parameters(2);
    gamma=10^parameters(3);
    Ky=tanh(b*Ky_linear+c);

elseif strcmp(cur_kernel,'Mixed_Tanh')

    b1=parameters(1);
    b2=parameters(2);
    c=parameters(3);
    gamma=10^parameters(4);
    Ky=tanh(b1*Ky_linear+b2*Ky_s+c);

end

Ky_before_norm=Ky;
Ky=Ky./mean(mean(abs(Ky)));

%% KCCA
A1_eig=(Kx+gamma*eye(tdim))\Ky*((Ky+gamma*eye(tdim))\Kx);
[a1_eig,b1_eig]=eig(A1_eig);
[val1_eig, idx1_eig] = max(diag(abs(real(b1_eig))));
wx=a1_eig(:,idx1_eig);

A2_eig=(Ky+gamma*eye(tdim))\Kx*((Kx+gamma*eye(tdim))\Ky);
[a2_eig,b2_eig]=eig(A2_eig);
[val2_eig, idx2_eig] = max(diag(abs(real(b2_eig))));
wy=a2_eig(:,idx2_eig);

%% Derivative 1: beta_Y
beta_Y=zeros(7*Q,1);
if strcmp(cur_kernel,'Linear')

    for i=1:7
        beta_Y((i-1)*Q+1:i*Q,1)=(wy'*YA{i})';
    end

elseif strcmp(cur_kernel,'Parabolic')

    for i=1:7
        beta_Y_temp=zeros(1,tdim);
        beta_Y_temp=beta_Y_temp+2*sum(Ky_linear,1).*wy'/norm_Ky_linear;
        beta_Y_temp=beta_Y_temp+(2*diag(Ky_linear).*wy/norm_Ky_linear)';
        beta_Y_temp=beta_Y_temp+2*b2*(1+tdim)/norm_Ky_linear*wy';
        beta_Y((i-1)*Q+1:i*Q,1)=(beta_Y_temp*YA{i})';
    end

elseif strcmp(cur_kernel,'Gaussian')

    for i=1:7
        beta_Y((i-1)*Q+1:i*Q,1)=(wy'*(-Ky_before_norm*YA{i}+sum(Ky_before_norm,2).*YA{i}))';
    end

elseif strcmp(cur_kernel,'Inverse')

    for i=1:7
        Ky3=Ky_before_norm.^3;
        beta_Y((i-1)*Q+1:i*Q,1)=(wy'*(-Ky3*YA{i}+sum(Ky3,2).*YA{i}))';
    end

elseif strcmp(cur_kernel,'Bounded_Linear')

    beta_Y=zeros(7*Q,1);
    for i=1:7
        beta_Y((i-1)*Q+1:i*Q,1)=(sum(mask_derivative,1).*wy')*YA{i}+(diag(mask_derivative).*wy)'*YA{i};
    end

elseif strcmp(cur_kernel,'Square')

    beta_Y=zeros(7*Q,1);
    for nf=1:7
        beta_Y((nf-1)*Q+1:nf*Q,1)=(sum(wy)*sum(YA{nf},1)-tdim*wy'*YA{nf})';
    end

elseif strcmp(cur_kernel,'Tanh')

    for i=1:7
        beta_Y((i-1)*Q+1:i*Q,1)=(wy'*(sum((1-Ky_before_norm.^2),2).*YA{i}+(1-diag(Ky_before_norm.^2)).*YA{i}))';
    end

elseif strcmp(cur_kernel,'Mixed_Tanh')

    beta_Y=zeros(7*Q,1);
    for i=1:7
        beta_Y_temp=zeros(1,tdim);
        beta_Y_temp=beta_Y_temp+b1/norm_Ky_linear*sum((1-Ky_before_norm.^2),1).*wy';
        beta_Y_temp=beta_Y_temp+b1/norm_Ky_linear*((1-diag(Ky_before_norm).^2).*wy)';
        beta_Y_temp=beta_Y_temp+2*b2/norm_Ky_s*((1-Ky_before_norm.^2)*wy)';
        beta_Y_temp=beta_Y_temp-2*b2/norm_Ky_s*sum((1-Ky_before_norm.^2),1).*wy';
        beta_Y((i-1)*Q+1:i*Q,1)=(beta_Y_temp*YA{i})';
    end

end

%% Compute sign
rx=corrcoef(X_eff,Kx*wx);
if rx(1,2)<0
    sign_corr=-1;
else
    sign_corr=1;
end

r=wx'*Kx*Ky*wy./sqrt(wx'*Kx*Kx*wx*wy'*Ky*Ky*wy);
if r<0
    sign_corr=-sign_corr;
end

%% Y=\tilde{Y}A
beta_Y4D=zeros(7,xres,yres,zres);
for i=1:7
    beta_Y4D(i,:,:,:)=reshape(beta_Y((i-1)*Q+1:i*Q),xres,yres,zres);
end

Alpha=zeros(xres,yres,zres);
for i=1:7
    Alpha=Alpha+squeeze(imfilter(beta_Y4D(i,:,:,:),F_gather(i,:,:,:)));
end

%% Sign, remove boundary and normalized
Alpha=Alpha*sign_corr;
Alpha(find(mask_signal==0))=0;
Alpha=Alpha/max(max(max(abs(Alpha))));

%% remove variable
clear YA beta_Y beta_Y4D

%% Shuffle overall
Y_ch=Voxel_shuffle_inverse(Y,Alpha,mask_signal);
[Alpha_ch]=Compute_derivative(Y_ch,F_gather,mask_signal,cur_kernel,...
    xres,yres,zres,tdim,Q,Kx,X_eff,parameters);
[TPR_ch,FPR_ch,AUC_ch,AUC01_ch]=Compute_ROC_ch(Alpha,Alpha_ch,mask_signal);
clear Y_ch

%% Shuffle small
Y_ch_small=Voxel_shuffle_inverse_small(Y,Alpha,mask_signal);
[Alpha_ch_small]=Compute_derivative(Y_ch_small,F_gather,mask_signal,cur_kernel,...
    xres,yres,zres,tdim,Q,Kx,X_eff,parameters);
[TPR_ch_small,FPR_ch_small,AUC_ch_small,AUC01_ch_small]=Compute_ROC_ch(Alpha,Alpha_ch_small,mask_signal);
clear Y_ch_small

%% Return
val_optimize=-AUC01_ch-AUC01_ch_small;

if flag_final

    [TPR_gr,FPR_gr,AUC_gr,AUC01_gr]=Compute_ROC_gr(Alpha,mask_signal,c1T1);
    save([pwd,'\result\',cur_kernel,'_derivative_',sub_name,'.mat'],...
        'parameters','Alpha','Kx','Ky','wx','wy','r',...
        'Alpha_ch','TPR_ch','FPR_ch','AUC_ch','AUC01_ch',...
        'Alpha_ch_small','TPR_ch_small','FPR_ch_small','AUC_ch_small','AUC01_ch_small',...
        'TPR_gr','FPR_gr','AUC_gr','AUC01_gr');

end

end

