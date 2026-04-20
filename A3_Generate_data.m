clear
clc

load('D:\03\HCP\data_dic_name.mat')
load('F_gather.mat')

for sub_idx=1:87
    
    load(['D:\03\HCP\data\',dic_name(sub_idx).name,'\raw_data.mat'])
    xres=91;
    yres=109;
    zres=91;
    tdim=390;
    Q=xres*yres*zres;

    %% Compute activation pattern
    mask_signal=zeros(xres,yres,zres);
    for i=1:xres
        for j=1:yres
            for k=1:zres
                if sum(abs(fMRIdatanii(:,i,j,k)))>0
                    mask_signal(i,j,k)=1;
                end
            end
        end
    end
    
    % remove boundary from mask
    mask_signal(1:3,:,:)=0;
    mask_signal(xres-2:xres,:,:)=0;
    mask_signal(:,1:3,:)=0;
    mask_signal(:,yres-2:yres,:)=0;
    mask_signal(:,:,1:3)=0;
    mask_signal(:,:,zres-2:zres)=0;
    
    Data2D=reshape(fMRIdatanii,tdim,Q);
    Y=(Data2D-mean(Data2D))./(std(Data2D)+10*eps);

    %% Detrend Y
    
    Y=Y./(sum(abs(Y),2)/sum(sum(sum(mask_signal))));

    %% YA
    Y4D=reshape(Y,tdim,xres,yres,zres);
    YA4D=zeros(7,tdim,xres,yres,zres);
    for i=1:7
        YA4D(i,:,:,:,:)=imfilter(Y4D,F_gather(i,:,:,:));
    end
    
    YA=cell(7,1);
    for i=1:7
        YA{i}=reshape(squeeze(YA4D(i,:,:,:,:)),tdim,Q);
    end

    save(['D:\03\HCP\data\',dic_name(sub_idx).name,'\filter_data_Y.mat'],'mask_signal','Y','YA','-v7.3')
    disp(sub_idx)

end