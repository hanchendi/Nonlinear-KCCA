function y = ZY_detrend(x,p,demean_flag)
if exist('demean_flag','var')==0 || isempty(demean_flag)==1
    demean_flag = 0;
end
tdim = size(x,1);
G = zeros(tdim,p);
for i = 0:p
    d = (1:tdim).^i;
    G(:,i+1) = d(:)/tdim^i;
end
y = x - G*(pinv(full(G))*x);
if demean_flag==0
    y = y+repmat(mean(x,'omitnan'),tdim,1);
end