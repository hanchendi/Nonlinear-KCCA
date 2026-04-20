clear
clc

a=2/sqrt(10+2*sqrt(5));
b=(1+sqrt(5))/sqrt(10+2*sqrt(5));

xx=-3:3;
X=zeros(7,7,7);
Y=zeros(7,7,7);
Z=zeros(7,7,7);
for i=1:7
    for j=1:7
        for k=1:7
            X(i,j,k)=xx(i);
            Y(i,j,k)=xx(j);
            Z(i,j,k)=xx(k);
        end
    end
end

% spacing=2mm
% normalized FWHM=FWHM/2
% FWHM=2.355\sigma

FWHM=4;
sigma=FWHM/2/2.355;
F_orig=exp(-1/(2*sigma^2)*(X.^2+Y.^2+Z.^2));
Giso=exp(-1/(2*sigma^2)*4*(X.^2+Y.^2+Z.^2));

n=[a 0 b;
    -a 0 b;
    b a 0;
    b -a 0;
    0 b a;
    0 b -a];
G_gather=zeros(7,7,7,7);
G_gather(1,:,:,:)=Giso;

XN=sqrt(X.^2+Y.^2+Z.^2);
XN(find(XN==0))=1;
X=X./XN;
Y=Y./XN;
Z=Z./XN;
for i=1:6
    XN=1./sqrt(X.^2+Y.^2+Z.^2);
    G_gather(1+i,:,:,:)=(1-Giso).*((n(i,1)*X+n(i,2)*Y+n(i,3)*Z).^2-1/6);
end

F_gather=zeros(7,7,7,7);
for i=1:7
    F_gather(i,:,:,:)=squeeze(G_gather(i,:,:,:)).*F_orig;
end

figure()
test1=sum(F_gather,1);
test2=F_orig;
plot(abs(test1(:)-test2(:)),'r*')

figure()
count=1;
for i=1:7
    for j=1:7
        subplot(7,7,count)
        A_plot=zeros(8,8);
        A_plot(1:7,1:7)=squeeze(F_gather(i,:,:,j));
        pcolor(A_plot)
        shading flat
        caxis([0 1])
        %colorbar
        count=count+1;
    end
end

save F_gather.mat F_gather
save F_orig.mat F_orig