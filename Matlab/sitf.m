%%%====================================================================%%%
% Georgia HCV transmission
% ODE function with 4 infection categories:
% susceptible, infected, treated, failed treatment
% Input defines disease progression, age, IDU, and sex categories
% update 16 November to add additional age categories

% function [dy,store] = sitf(t,y,param)
function dy = sitf(t,y,param)

% initialize equation vector
dy = zeros(length(y),1);

%% Define parameters from input vector
% no of disease progression categories
m=param.m;
% no of age categories
p=param.p;
% no of IDU categories
r=param.r;
% no of sex categories
w=param.w;

%%% Transition Matrices, from cols to rows
% Disease Progression susceptible
diseasemats = param.diseasemats;
          
% Disease Progression infected
diseasemati = param.diseasemati;

% Age progression 
agemat =  param.agemat;
          
% Birth/Recruitment by age category and sex
influxmat = param.influxmat;

% Disease related death
muvec = param.muvec;

% Age and sex-specific death
mumat = param.mumat;
     
% Force of Infection  
% general population
I_all = sum(y(param.I_all));
N_all = sum(y);
I_young = sum(y(param.I_young));
N_young = sum(y(param.N_young));

beta = param.beta;
betaY = 1;


% if length(param.reducebeta) == 1
%     scalebeta = param.reducebeta;
% else
%     tclose = max(param.reducebeta(2,(t - param.reducebeta(2,:)) >= 0));
%     scalebeta = param.reducebeta(1,param.reducebeta(2,:)==tclose); 
% end

% pi_all = param.beta*I_all/N_all;

if t >= param.betayear
    beta = param.beta * param.betarecent;
end

weighted = (I_all - I_young + betaY*I_young)/(N_all - N_young + betaY*N_young);
pi_young = betaY*beta*(weighted);
pi_old = beta*(weighted);


% IDU transmission
% theta = param.theta; 
% thetaY = param.thetayoung;
% thetaR = param.thetarecent;

I_idu = sum(y(param.I_idu));
N_idu = sum(y(param.N_idu));
I_idu_young = sum(y(param.I_idu_young));
N_idu_young = sum(y(param.N_idu_young));

nsp_cov = 0;
if param.nspextra==1
    if t > param.treatswitch && param.HRscale == 88
        nsp_cov = 0.75;
    else
        nsp_cov = min(interp1q(param.nsp(:,1),param.nsp(:,2),t)/N_idu,1);
    end
end

if t > param.treatswitch && param.HRscale == 88
    ost_cov = 0.75;
else
    ost_cov = min(interp1q(param.ost(:,1),param.ost(:,2),t)/N_idu,1);
end
    

nsp_eff = param.nsp_eff;


if N_idu == 0; 
   pi_y_hold_old = 0;
   pi_y_hold_young = 0;
else
   pi_y_hold_old = param.theta*((1-param.mixing)*I_idu/N_idu + param.mixing*(I_idu-I_idu_young)/(N_idu-N_idu_young));   
   pi_y_hold_young = param.theta*((1-param.mixing)*I_idu/N_idu + param.mixing*(I_idu_young)/(N_idu_young));
end


phi_hold = (1 - ost_cov - nsp_cov + (ost_cov*nsp_cov)) + ...
    ost_cov*(1 - nsp_cov)*param.ost_eff + nsp_cov*(1-ost_cov)*nsp_eff ...
    + ost_cov*nsp_cov*param.ost_eff*nsp_eff;

phi_nsp = 1;
if param.nspextra==0
    if t >= 2002 && t <= 2012
        phi_nsp = interp1(param.nspother(1,:),param.nspother(2,:),t);
    elseif t> 2012
        phi_nsp = param.nspother(2,2);
    elseif t>= param.treatswitch && param.HRscale~=99 && param.HRscale~=88
        phi_nsp = param.HRscale; % this only halves the impact of it
    end
end


pi_y_old = phi_nsp*phi_hold*pi_y_hold_old;
pi_y_young = phi_nsp*phi_hold*pi_y_hold_young;

if t < param.pidu1 || t > param.elimpwid
   pi_y_old = 0;
   pi_y_young = 0;
end

% Treatment

% Rate of treatment to get the appropriate number of treatments per year
% How are those treatments divided by disease and IDU state
% if t < 2015 % TOOK OUT
treatrate = 0;
treatmat = param.treatmat1;
treatratelag = 0;
if t >= 2015+121/365 && t < param.treatswitch
    treatrate = param.rate1;  
    treatmat = param.treatmat1;
    
elseif t >= param.treatswitch && t <= param.treatswitchlag
    treatrate = param.rate2;
    treatmat = param.treatmat2;
    
elseif t > param.treatswitchlag
    treatrate = param.rate3;
    treatmat = param.treatmat2;
end

% 
if t >= param.turnoff
    treatrate=0;
end

treatnums = zeros(length(y)-1,1);

% t > 2018.7
% treatrate
% treatmat


if treatrate ~= 0 && t >= param.treatswitch && param.treat100 ==0 && param.treatpercent==0
    % What number of treatments are given to each category?
%     test='calc_treat'
    treatnums = calc_treat(y,treatmat,treatrate,param.lookup);
elseif treatrate~=0 && t >= 2015+121/365 && t < param.treatswitch && param.treat100 ==0 && param.treatpercent==0 && param.treatreal==1
%    test='wrong2'
%     test='calc_treat_data'
   treatnums = calc_treat_data(y,t,param.lookup,param.idurun,param.remove); 
elseif treatrate~=0 && t >= 2015+121/365 && t < param.treatswitch && param.treat100 ==0 && param.treatpercent==0 && param.treatreal==0
   treatnums = calc_treat(y,treatmat,treatrate,param.lookup);
    
elseif treatrate~=0 && param.treat100 == 1 && t >= param.treatswitch && t < 2018 && param.treatpercent==0%t >= 2015+121/365 && t < 2016+121/365
%    test='correct'
   treatnums = calc_treat_few(y,treatrate,param.lookup,param.idurun);
elseif treatrate~=0 && param.treatpercent == 1 && t >= param.treatswitch && param.treat100==0
   treatnums = calc_treat_percent(y,treatrate,param.lookup,param.idurun);
end

% if t > 2015
%     sum(treatnums) % this is the sum of proportions
% end

% seed infection in PWID
seedpwid = 0;
if t >= param.pidu1 && t < (param.pidu1 + 5)
    seedpwid = 0.10;
end


alphaF =  param.alpha(1,:);
if t >= 2016+61/366
    alphaF = param.alpha(2,:);
end


% % initialize for output of counts
% treated_count = 0;
% new_inf = 0;
          
%% Equation Loops

ind = 1;
% disease categories
for i=1:m;
    % age categories
    for j=1:p;
        % IDU categories
        for k=1:r;
            % sex categories
            for n=1:w;
                
            % recruitment to population 
            influxif = (i == 1 & k == 1);
            
            indDis = param.indDis_A(:,i,j,k,n);
            indAge = param.indAge_A(:,i,j,k,n);
            indIDU = param.indIDU_A(:,i,j,k,n);
            
%             iduif = (j==2 & k ==2); % young IDU
            iduif2 = (k==2); % all IDU
            
            % young adult
            youngif = (j <= 4); % under 30
            yaif = (j == 2 | j == 3 | j == 4);
            oldidu = (j == 9 & k > 1);
            old = (j == 9);
           
            
            alpha = alphaF(1);
            if i >= 3
                alpha = alphaF(2);
            end
            
            idumat = param.idurecmatm(:,:,j); % placeholder

            if n == 1 % male
                    idumat = param.idurecmatm(:,:,j);
                elseif n == 2 % female
                    idumat = param.idurecmatf(:,:,j);
            end
            
            if (t >= param.pidu2 && t <= param.pidu3)
                    idumat(:,1) = idumat(:,1)*param.pidu4;
                elseif (t > param.pidu3)
                    idumat(:,1) = idumat(:,1)*param.pidu4/param.pidu5;
            end
            
         
            
            if t < param.pidu1
                idumat = zeros(size(idumat));
            end
            
            if (t > param.pidu3) % increase cessation rate after peak injecting ends
                 idumat(:,2) = idumat(:,2)*param.pidu10;
            end
            
            
            
            % Base SITF model
            % Susceptible
            dy(ind) = influxmat(n,j)*influxif - mumat(n,j)*y(ind)*~iduif2... % birth, death
                    + ~old*sum(diseasemats(i,:)'.*y(indDis(mod(indDis,3)==1)))...
                    + old*sum(param.diseasematsold(i,:)'.*y(indDis(mod(indDis,3)==1)))...% disease progression
                    + sum(agemat(j,:)'.*y(indAge(mod(indAge,3)==1)))... % age progression
                    + sum(idumat(k,:)'.*y(indIDU(mod(indIDU,3)==1))) ... % IDU progression
                    - seedpwid*yaif*iduif2*y(ind) ... ## send new IDU to chronic
                    - muvec(i)*y(ind) - y(ind)*param.nu1*mumat(n,j)*iduif2 ... % disease related death, IDU death 
                    - youngif*y(ind)*pi_young - ~youngif*y(ind)*pi_old - youngif*iduif2*y(ind)*pi_y_young - ~youngif*iduif2*y(ind)*pi_y_old ...% - iduif2*adult*y(ind)*pi_y/2 ...% - olderidu*y(ind)*pi_y_2... % infection
                    + param.omega*alpha*y(ind+2); % successful treatment 
        
            % Chronic infected
            dy(ind+1) = -mumat(n,j)*y(ind+1)*~iduif2... % death
                + ~old*sum(diseasemati(i,:)'.*y(indDis(mod(indDis,3)==2)))...
                + old*sum(param.diseasematiold(i,:)'.*y(indDis(mod(indDis,3)==2)))...% disease progression
                + sum(agemat(j,:)'.*y(indAge(mod(indAge,3)==2))) ... % age progression
                + sum(idumat(k,:)'.*y(indIDU(mod(indIDU,3)==2))) ... % IDU progression
                + seedpwid*yaif*iduif2*y(ind) ... ## new IDU infected
                - muvec(i)*y(ind+1) - y(ind+1)*param.nu1*mumat(n,j)*iduif2... % disease related death, IDU death 
                + youngif*y(ind)*pi_young + ~youngif*y(ind)*pi_old + youngif*iduif2*y(ind)*pi_y_young + ~youngif*iduif2*y(ind)*pi_y_old ... %+ iduif2*adult*y(ind)*pi_y/2 ...%+ olderidu*y(ind)*pi_y_2... % infection
                - treatnums(ind+1) ... %   - treatnums(ind+1)*y(ind+1)... % treatment 
                + param.omega*(1-alpha)*y(ind+2); % unsuccessful treatment
            
            % Treatment (disease progression like susceptibles)
            dy(ind+2) = -mumat(n,j)*y(ind+2)*~iduif2... % death
                + ~old*sum(diseasemats(i,:)'.*y(indDis(mod(indDis,3)==0)))...
                + old*sum(param.diseasematsold(i,:)'.*y(indDis(mod(indDis,3)==0)))...% disease progression
                + sum(agemat(j,:)'.*y(indAge(mod(indAge,3)==0))) ... % age progression
                + sum(idumat(k,:)'.*y(indIDU(mod(indIDU,3)==0))) ... % IDU progression
                - muvec(i)*y(ind+2) - y(ind+2)*param.nu1*mumat(n,j)*iduif2... % disease related death, IDU death
                + treatnums(ind+1) ... % + treatnums(ind+1)*y(ind+1)... % treatment
                - param.omega*y(ind+2); % rate of completing treatment 
            
%             new_inf = new_inf + youngif*y(ind)*pi_young + ~youngif*y(ind)*pi_old + youngif*iduif2*y(ind)*pi_y_young + ~youngif*iduif2*y(ind)*pi_y_old + seedpwid*yaif*iduif2*y(ind) + seedpwid*yaif*iduif2*y(ind);

            ind = ind + 3;
            
            end
        end
    end
end


% % calculate treatment numbers given
dy(811) = dy(811) + sum(treatnums);
% % calculate new infections
% dy(812) = dy(812) + new_inf;
            

end
