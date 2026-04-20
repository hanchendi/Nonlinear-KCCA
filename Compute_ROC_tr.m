function [TPR,FPR,AUC,AUC01] = Compute_ROC_tr(Alpha,Activation,varargin)

%% Compute ROC curve based on real ground truth
% varargin is not empty if there exist mask
% Alpha should take absolutely value if needed
% Activation should be nonzero when the ground truth exist

if length(varargin)>0
    mask_signal=varargin{1};
    qvec_signal=find(mask_signal==1);
    Alpha=Alpha(qvec_signal);
    Activation=Activation(qvec_signal);
else
    Alpha=Alpha(:);
    Activation=Activation(:);
end

[value_Aalpha,idx_Alpha]=sort(Alpha);

M=length(Alpha);
FPR=zeros(1,M);
TPR=zeros(1,M);

l_active=length(find(Activation>0));
l_nonactive=length(find(Activation==0));

a=0;
b=0;

for i=M:-1:1

    if Activation(idx_Alpha(i))>0
        a=a+1;
    else
        b=b+1;
    end

    TPR(i)=a/l_active;
    FPR(i)=b/l_nonactive;

end

AUC=0;
for i=1:M-1
    AUC=AUC+TPR(i)*(-FPR(i+1)+FPR(i));
end

AUC01=0;
for i=M-1:-1:1
    if FPR(i)>0.1
        break
    end
    AUC01=AUC01+TPR(i)*(-FPR(i+1)+FPR(i));
end

end