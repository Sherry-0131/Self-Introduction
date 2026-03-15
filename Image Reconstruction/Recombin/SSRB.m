

function out=Obtain_SSRB(model2,Parameters)
[m,n]= size(model2);
c=156;
maxi = m/c;
for i = 1:maxi
    FIG{i} = model2(1+c*(i-1):c*i,:);
end
out = FIG;