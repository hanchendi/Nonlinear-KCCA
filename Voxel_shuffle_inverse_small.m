function [Y_ch]=Voxel_shuffle_inverse_small(Y,Alpha,mask_signal)

xres=91;
yres=109;
zres=91;

Q=xres*yres*zres;

qvec_signal=find(mask_signal==1);
l_signal=length(qvec_signal);

R_switch=[0.85 0.9 0.95];
N_switch=length(R_switch)-1;

corr_1D=reshape(Alpha,Q,1);
corr_1D=corr_1D(qvec_signal);
[out,idx] = sort(corr_1D);

%% Switch the voxel
q_cell_before=cell(N_switch,1);
q_cell_after=cell(N_switch,1);

for i=1:N_switch

    q_temp=qvec_signal(idx(floor(l_signal*R_switch(i))+1:floor(l_signal*R_switch(i+1))));
    q_cell_before{i}=q_temp;
    q_cell_after{i}=flip(q_temp);

end

%% Change the dimension and compute again

Y_ch=Y;
for i=1:N_switch
    Y_ch(:,q_cell_after{i})=Y(:,q_cell_before{i});
end

end