%%%====================================================================%%%
% Georgia HCV transmission
% Calculate number of treatments for each group at a given time point
% for initially treating a small number of people

function treatnums = calc_treat_few(y,treatrate,lookup,idurun)
 
idu = idurun;
l1 = lookup(:,5)==2 & (lookup(:,1)>=1 & lookup(:,1)<=3); % equal

if idu == 0
    l1 = lookup(:,5)==2 & (lookup(:,1)>=1 & lookup(:,1)<=3) & lookup(:,3)~=2; % no pwid
elseif idu==-1
    l1 = lookup(:,5)==2 & (lookup(:,1)>=1 & lookup(:,1)<=3) & lookup(:,3)==2; % only pwid
elseif idu==2
    l1 = lookup(:,5)==2 & lookup(:,1)==3; % cirrhosis only
elseif idu==3
    l1 = lookup(:,5)==2 & (lookup(:,1)>=1 & lookup(:,1)<=3) & (lookup(:,2)>=1 & lookup(:,2)<=2); % <18
elseif idu==4
    l1 = lookup(:,5)==2 & (lookup(:,1)>=1 & lookup(:,1)<=3) & (lookup(:,2)>=3 & lookup(:,2)<=4); % 18-29
elseif idu==5
    l1 = lookup(:,5)==2 & (lookup(:,1)>=1 & lookup(:,1)<=3) & (lookup(:,2)>=5); % 30+
end

infelig = sum(y(l1));

if treatrate < infelig
    proportion = treatrate/infelig;
    treatnums = (min([1 proportion]))*l1;
else
    treatnums = 1*l1; 
end

end