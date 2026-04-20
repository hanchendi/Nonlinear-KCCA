function [TPR,FPR,AUC,AUC01] = Compute_ROC_gr(Alpha,mask_signal,c1T1)

%% Compute ROC curve based on gray matter
% The threshold is 0.5 for the gray matter

threshold_gray=0.5;

qvec=find(mask_signal==1);

xres=length(Alpha(:,1,1));
yres=length(Alpha(1,:,1));
zres=length(Alpha(1,1,:));

Gray_matter=zeros(xres,yres,zres);
Gray_matter(find(c1T1>threshold_gray))=1;
Ground_truth_1D=Gray_matter(qvec);
Aalpha_1D=Alpha(qvec);
[value_Aalpha,idx_Aalpha]=sort(Aalpha_1D);

M=length(Aalpha_1D);
FPR=zeros(1,M);
TPR=zeros(1,M);

l_active=length(find(Ground_truth_1D==1));
l_nonactive=length(find(Ground_truth_1D==0));

a=0;
b=0;

for i=M:-1:1

    if Ground_truth_1D(idx_Aalpha(i))>0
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