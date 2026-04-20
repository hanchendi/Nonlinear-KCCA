function [Alpha_ch]=Compute_derivative(Y_ch,F_gather,mask_signal,cur_kernel,...
    xres,yres,zres,tdim,Q,Kx,X_eff,parameters)

%% Compute YA_ch
Y4D_ch=reshape(Y_ch,tdim,xres,yres,zres);
Ky_s_ch=zeros(tdim,tdim);
Ky_linear_ch=zeros(tdim,tdim);
YA_ch=cell(7,1);

for i=1:7
    YA_ch{i}=imfilter(Y4D_ch,F_gather(i,:,:,:));
    YA_ch{i}=reshape(YA_ch{i},tdim,Q);

    if strcmp(cur_kernel,'Linear') || strcmp(cur_kernel,'Bounded_Linear') || strcmp(cur_kernel,'Parabolic')...
            || strcmp(cur_kernel,'Tanh') || strcmp(cur_kernel,'Mixed_Tanh')

        Ky_linear_ch=Ky_linear_ch+YA_ch{i}*YA_ch{i}';
    end

    if strcmp(cur_kernel,'Gaussian') || strcmp(cur_kernel,'Inverse') || strcmp(cur_kernel,'Square') ||...
            strcmp(cur_kernel,'Mixed_Tanh')
        Ky_s_ch=Ky_s_ch+YA_ch{i}.^2*ones(Q,tdim)-2*YA_ch{i}*YA_ch{i}'+ones(tdim,Q)*(YA_ch{i}').^2;
    end

end

if strcmp(cur_kernel,'Linear') || strcmp(cur_kernel,'Bounded_Linear') || strcmp(cur_kernel,'Parabolic')...
        || strcmp(cur_kernel,'Tanh') || strcmp(cur_kernel,'Mixed_Tanh')
    norm_Ky_linear_ch=mean(mean(abs(Ky_linear_ch)));
    Ky_linear_ch=Ky_linear_ch/norm_Ky_linear_ch;
end

if strcmp(cur_kernel,'Gaussian') || strcmp(cur_kernel,'Inverse') || strcmp(cur_kernel,'Square')...
        || strcmp(cur_kernel,'Mixed_Tanh')
    norm_Ky_s_ch=mean(mean(abs(Ky_s_ch)));
    Ky_s_ch=Ky_s_ch/norm_Ky_s_ch;
end

%% Ky_ch
if strcmp(cur_kernel,'Linear')
    
    gamma=10^parameters(1);
    Ky_ch=Ky_linear_ch;

elseif strcmp(cur_kernel,'Parabolic')
    
    b2=parameters(1);
    gamma=10^parameters(2);
    Ky_ch=(Ky_linear_ch+b2).^2;

elseif strcmp(cur_kernel,'Gaussian')
    
    sigma2=parameters(1);
    gamma=10^parameters(2);
    Ky_ch=exp(-Ky_s_ch/sigma2);

elseif strcmp(cur_kernel,'Inverse')
    
    b2=parameters(1);
    gamma=10^parameters(2);
    Ky_ch=1./sqrt(Ky_s_ch+b2);

elseif strcmp(cur_kernel,'Bounded_Linear')
    
    c=parameters(1);
    gamma=10^parameters(2);
    Ky_ch=Ky_linear_ch;
    mask_derivative_ch=ones(tdim,tdim);
    mask_derivative_ch(find(Ky_ch>=c))=0;
    Ky_ch(find(Ky_ch>c))=c;
    Ky_ch = Ky_ch/mean(mean(abs(Ky_ch)));

elseif strcmp(cur_kernel,'Square')
    
    gamma=10^parameters(1);
    Ky_ch=Ky_s_ch;

elseif strcmp(cur_kernel,'Tanh')
    
    b=parameters(1);
    c=parameters(2);
    gamma=10^parameters(3);
    Ky_ch=tanh(b*Ky_linear_ch+c);

elseif strcmp(cur_kernel,'Mixed_Tanh')
    
    b1=parameters(1);
    b2=parameters(2);
    c=parameters(3);
    gamma=10^parameters(4);
    Ky_ch=tanh(b1*Ky_linear_ch+b2*Ky_s_ch+c);

end

Ky_before_norm_ch=Ky_ch;
Ky_ch=Ky_ch./mean(mean(abs(Ky_ch)));

%% KCCA_ch
A1_eig=(Kx+gamma*eye(tdim))\Ky_ch*((Ky_ch+gamma*eye(tdim))\Kx);
[a1_eig,b1_eig]=eig(A1_eig);
[val1_eig, idx1_eig] = max(diag(abs(real(b1_eig))));
wx_ch=a1_eig(:,idx1_eig);

A2_eig=(Ky_ch+gamma*eye(tdim))\Kx*((Kx+gamma*eye(tdim))\Ky_ch);
[a2_eig,b2_eig]=eig(A2_eig);
[val2_eig, idx2_eig] = max(diag(abs(real(b2_eig))));
wy_ch=a2_eig(:,idx2_eig);

%% beta_ch

beta_Y_ch=zeros(7*Q,1);
if strcmp(cur_kernel,'Linear')

    for i=1:7
        beta_Y_ch((i-1)*Q+1:i*Q,1)=(wy_ch'*YA_ch{i})';
    end

elseif strcmp(cur_kernel,'Parabolic')

    for i=1:7
        beta_Y_temp_ch=zeros(1,tdim);
        beta_Y_temp_ch=beta_Y_temp_ch+2*sum(Ky_linear_ch,1).*wy_ch'/norm_Ky_linear_ch;
        beta_Y_temp_ch=beta_Y_temp_ch+(2*diag(Ky_linear_ch).*wy_ch/norm_Ky_linear_ch)';
        beta_Y_temp_ch=beta_Y_temp_ch+2*b2*(1+tdim)/norm_Ky_linear_ch*wy_ch';
        beta_Y_ch((i-1)*Q+1:i*Q,1)=(beta_Y_temp_ch*YA_ch{i})';
    end

elseif strcmp(cur_kernel,'Gaussian')

    for i=1:7
        beta_Y_ch((i-1)*Q+1:i*Q,1)=(wy_ch'*(-Ky_before_norm_ch*YA_ch{i}+sum(Ky_before_norm_ch,2).*YA_ch{i}))';
    end

elseif strcmp(cur_kernel,'Inverse')

    for i=1:7
        Ky3_ch=Ky_before_norm_ch.^3;
        beta_Y_ch((i-1)*Q+1:i*Q,1)=(wy_ch'*(-Ky3_ch*YA_ch{i}+sum(Ky3_ch,2).*YA_ch{i}))';
    end

elseif strcmp(cur_kernel,'Bounded_Linear')

    beta_Y_ch=zeros(7*Q,1);
    for i=1:7
        beta_Y_ch((i-1)*Q+1:i*Q,1)=(sum(mask_derivative_ch,1).*wy_ch')*YA_ch{i}+(diag(mask_derivative_ch).*wy_ch)'*YA_ch{i};
    end

elseif strcmp(cur_kernel,'Square')

    beta_Y_ch=zeros(7*Q,1);
    for nf=1:7
        beta_Y_ch((nf-1)*Q+1:nf*Q,1)=(sum(wy_ch)*sum(YA_ch{nf},1)-tdim*wy_ch'*YA_ch{nf})';
    end

elseif strcmp(cur_kernel,'Tanh')

    for i=1:7
        beta_Y_ch((i-1)*Q+1:i*Q,1)=(wy_ch'*(sum((1-Ky_before_norm_ch.^2),2).*YA_ch{i}+(1-diag(Ky_before_norm_ch.^2)).*YA_ch{i}))';
    end

elseif strcmp(cur_kernel,'Mixed_Tanh')

    beta_Y_ch=zeros(7*Q,1);
    for i=1:7
        beta_Y_temp_ch=zeros(1,tdim);
        beta_Y_temp_ch=beta_Y_temp_ch+b1/norm_Ky_linear_ch*sum((1-Ky_before_norm_ch.^2),1).*wy_ch';
        beta_Y_temp_ch=beta_Y_temp_ch+b1/norm_Ky_linear_ch*((1-diag(Ky_before_norm_ch).^2).*wy_ch)';
        beta_Y_temp_ch=beta_Y_temp_ch+2*b2/norm_Ky_s_ch*((1-Ky_before_norm_ch.^2)*wy_ch)';
        beta_Y_temp_ch=beta_Y_temp_ch-2*b2/norm_Ky_s_ch*sum((1-Ky_before_norm_ch.^2),1).*wy_ch';
        beta_Y_ch((i-1)*Q+1:i*Q,1)=(beta_Y_temp_ch*YA_ch{i})';
    end

end


%% Compute sign
rx_ch=corrcoef(X_eff,Kx*wx_ch);
if rx_ch(1,2)<0
    sign_corr_ch=-1;
else
    sign_corr_ch=1;
end

r_ch=wx_ch'*Kx*Ky_ch*wy_ch./sqrt(wx_ch'*Kx*Kx*wx_ch*wy_ch'*Ky_ch*Ky_ch*wy_ch);
if r_ch<0
    sign_corr_ch=-sign_corr_ch;
end

%% Y=\tilde{Y}A
beta_Y4D_ch=zeros(7,xres,yres,zres);
for i=1:7
    beta_Y4D_ch(i,:,:,:)=reshape(beta_Y_ch((i-1)*Q+1:i*Q),xres,yres,zres);
end

Alpha_ch=zeros(xres,yres,zres);
for i=1:7
    Alpha_ch=Alpha_ch+squeeze(imfilter(beta_Y4D_ch(i,:,:,:),F_gather(i,:,:,:)));
end

%% Sign, remove boundary and normalized
Alpha_ch=Alpha_ch*sign_corr_ch;
Alpha_ch(find(mask_signal==0))=0;
Alpha_ch=Alpha_ch/max(max(max(abs(Alpha_ch))));

end