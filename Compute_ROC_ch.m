function [TPR,FPR,AUC,AUC01]=Compute_ROC_ch(Alpha,Alpha_ch,varargin)

%% Compute ROC curve between Alpha and Alpha_ch
% varargin is not empty if there exist mask
% Alpha and Alpha_ch should take absolutely value if needed

if length(varargin)>0
    mask_signal=varargin{1};
    qvec_signal=find(mask_signal==1);
    Alpha=Alpha(qvec_signal);
    Alpha_ch=Alpha_ch(qvec_signal);
else
    Alpha=Alpha(:);
    Alpha_ch=Alpha_ch(:);
end

Q=length(Alpha);

Alpha_1D=reshape(Alpha,Q,1);
[val,idx] = sort(Alpha_1D);

Alpha_1D_ch=reshape(Alpha_ch,Q,1);
[val_ch,idx_ch] = sort(Alpha_1D_ch);

val_threshold=val(floor(Q*0.9));
l_active=length(find(Alpha_1D>val_threshold));
l_nonactive=length(find(Alpha_1D<=val_threshold));

FPR=zeros(1,Q);
TPR=zeros(1,Q);

a=0;
b=0;

for i=Q:-1:1

    if Alpha_1D(idx_ch(i))>val_threshold
        a=a+1;
    else
        b=b+1;
    end

    TPR(i)=a/l_active;
    FPR(i)=b/l_nonactive;

end

AUC=0;
for i=1:Q-1
    AUC=AUC+TPR(i)*(-FPR(i+1)+FPR(i));
end

AUC01=0;
for i=Q-1:-1:1

    if FPR(i)>0.1
        break
    end
    AUC01=AUC01+TPR(i)*(-FPR(i+1)+FPR(i));
    
end

end