function [Y_ch]=Voxel_shuffle_inverse_abs(Y,Alpha,mask_signal)

qvec_signal=find(mask_signal==1);
Q=length(qvec_signal);

Alpha=Alpha(qvec_signal);

Alpha_abs=abs(Alpha);
Alpha_abs_1D=reshape(Alpha_abs,Q,1);
[val,~]=sort(Alpha_abs_1D);
activate_threshold=val(floor(Q*0.9));

Alpha_1D=reshape(Alpha,Q,1);
[val,idx]=sort(Alpha_1D);

T=[];
if val(1)<-activate_threshold
    for i=1:Q-1
        if val(i)<=-activate_threshold && val(i+1)>-activate_threshold
            T=[T i];
            break
        end
    end
end

if val(Q)>activate_threshold
    for i=1:Q-1
        if val(i)<=activate_threshold && val(i+1)>activate_threshold
            T=[T i];
            break
        end
    end
end

T=[1 T Q];
N_switch=length(T)-1;

%% Switch the voxel
q_cell_before=cell(N_switch,1);
q_cell_after=cell(N_switch,1);

for i=1:N_switch

    q_temp=idx(T(i):T(i+1));
    q_cell_before{i}=q_temp;
    q_cell_after{i}=flip(q_temp);

end

%% Change the dimension and compute again

Y_ch=Y;
for i=1:N_switch
    Y_ch(:,qvec_signal(q_cell_after{i}))=Y(:,qvec_signal(q_cell_before{i}));
end

end