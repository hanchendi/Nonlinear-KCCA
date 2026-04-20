function [Alpha] = Compute_single_voxel(Y,F_orig,mask_signal,X_eff)

xres=91;
yres=109;
zres=91;
tdim=length(X_eff);
Q=xres*yres*zres;

F_4D=zeros(1,7,7,7);
F_4D(1,:,:,:)=F_orig;
Y4D=reshape(Y,tdim,xres,yres,zres);
YA4D=imfilter(Y4D,F_4D);
YA=reshape(YA4D,tdim,Q);

for i=1:1
    temp=X_eff(:,i);
    temp=temp-mean(temp);
    temp=temp/sqrt(mean(temp.^2));
    X(:,i)=temp;
end

corr_3D=zeros(xres,yres,zres);
for i=1:Q

    y=squeeze(YA(:,i));

    if mask_signal(i)>0

        y=y-mean(y);
        y=y/sqrt(mean(y.^2));
        r=corrcoef(X,y);
        
        [j1,j2,j3]=ind2sub([xres,yres,zres],i);
        if isnan(r(1,2))
            corr_3D(j1,j2,j3)=0;
        else
            corr_3D(j1,j2,j3)=r(1,2);
        end
        
    end
end

corr_3D=corr_3D/max(max(max(abs(corr_3D))));

Alpha=corr_3D;
end