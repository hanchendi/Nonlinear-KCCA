function [Y_ch]=Voxel_shuffle_inverse_small_abs(Y,Alpha,mask_signal)

qvec_signal=find(mask_signal==1);
Q=length(qvec_signal);

Alpha=Alpha(qvec_signal);
Alpha_abs=abs(Alpha);
Alpha_abs_1D=reshape(Alpha_abs,Q,1);
[val,~]=sort(Alpha_abs_1D);
activate_threshold=val(floor(Q*0.9));

Alpha_1D=reshape(Alpha,Q,1);
[val,idx]=sort(Alpha_1D);

R=[];
if val(1)<-activate_threshold
    for i=1:Q-1
        if val(i)<=-activate_threshold && val(i+1)>-activate_threshold
            R=[R; floor(i/2)+1 i;];
            R=[R; i+1 i+1+floor(i/2);];
            break
        end
    end
end

if val(Q)>activate_threshold
    for i=1:Q-1
        if val(i)<=activate_threshold && val(i+1)>activate_threshold
            R=[R; i-1-floor((Q-i)/2) i-1];
            R=[R; i floor((Q-i)/2)+i];
            break
        end
    end
end

if length(R)>0
    N_switch=length(R(:,1));
else
    N_switch=0;
end

%% Switch the voxel
q_cell_before=cell(N_switch,1);
q_cell_after=cell(N_switch,1);

for i=1:N_switch

    q_temp=idx(R(i,1):R(i,2));
    q_cell_before{i}=q_temp;
    q_cell_after{i}=flip(q_temp);

end

%% Change the dimension and compute again

Y_ch=Y;
for i=1:N_switch
    Y_ch(:,qvec_signal(q_cell_after{i}))=Y(:,qvec_signal(q_cell_before{i}));
end

end