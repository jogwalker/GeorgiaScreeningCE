function var = modeloutput(param,Y,tSpan)

    lookup = param.lookup;
    idu = lookup(:,3)==2;
    iduex = lookup(:,3)==3;
    iduev2 = idu | iduex;
    inf = lookup(:,5)==2;
    sus = lookup(:,5)==1;
    dc = lookup(:,1)==4;
    hcc = lookup(:,1)==5;
    youngadult = lookup(:,2)>2 & lookup(:,2)<=4; %18-29
    adult30s = lookup(:,2)>=5 & lookup(:,2)<=6; % new age groups
    adult40s = lookup(:,2)>=7 & lookup(:,2)<=8; % new age groups
    adult = lookup(:,2)>=5 & lookup(:,2)<=8;
    oldadult = lookup(:,2)==9;
    young = lookup(:,2)<=2; % <18
    male = lookup(:,4)==1;
    female = lookup(:,4)==2;
    mild = lookup(:,1)==1;
    moderate = lookup(:,1)==2;
    cc = lookup(:,1)==3;
    age1 = lookup(:,2)==1; %<15
    age2 = lookup(:,2)==2; %15-17
    age3 = lookup(:,2)==3; %18-24
    age4 = lookup(:,2)==4; %25-29
    age5 = lookup(:,2)==5; 
    age6 = lookup(:,2)==6;
    age7 = lookup(:,2)==7;
    age8 = lookup(:,2)==8;
    older25 = lookup(:,2)>=4;



    
    var = zeros([105 size(Y,1)]); % how many outputs
        
    for i=1:size(Y,1) % timesteps
        y = Y(i,1:810); % cut off last one 
        t = tSpan(i);
        I_all = sum(y(param.I_all));
        N_all = sum(y);
        I_young = sum(y(param.I_young));
        N_young = sum(y(param.N_young));

        beta = param.beta;
        betaY = 1;
%         betaY = param.betayoung;
%     if length(param.reducebeta) == 1
%             scalebeta = param.reducebeta;
%     else
%     tclose = max(param.reducebeta(2,(t - param.reducebeta(2,:)) >= 0));
%     scalebeta = param.reducebeta(1,param.reducebeta(2,:)==tclose); 
%     end

%     pi_all = scalebeta*param.beta*I_all/N_all;

    weighted = (I_all - I_young + betaY*I_young)/(N_all - N_young + betaY*N_young);
    pi_young = betaY*beta*(weighted);
    pi_old = beta*(weighted);
    
I_idu = sum(y(param.I_idu));
N_idu = sum(y(param.N_idu));
I_idu_young = sum(y(param.I_idu_young));
N_idu_young = sum(y(param.N_idu_young));

nsp_cov = 0;
if param.nspextra==1
    nsp_cov = min(interp1q(param.nsp(:,1),param.nsp(:,2),t)/N_idu,1);
end
ost_cov = min(interp1q(param.ost(:,1),param.ost(:,2),t)/N_idu,1);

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
    elseif t>= 2017 && param.HRscale~=99
        phi_nsp = param.HRscale;
    end
end


pi_y_old = phi_nsp*phi_hold*pi_y_hold_old;
pi_y_young = phi_nsp*phi_hold*pi_y_hold_young;


    if t < param.pidu1 || t > param.elimpwid
         pi_y_old = 0;
         pi_y_young = 0;
    end

        
% treatrate = 0;
% treatmat = param.treatmat1;
% treatratelag = 0;
% if t >= 2015+121/365 && t < param.treatswitch
%     treatrate = param.rate1;  
%     treatmat = param.treatmat1;
%     
% elseif t >= param.treatswitch && t <= param.treatswitchlag
%     treatrate = param.rate2;
%     treatmat = param.treatmat2;
%     
% elseif t > param.treatswitchlag
%     treatrate = param.rate3;
%     treatmat = param.treatmat2;
% end
% 
% 
% % 
% if t >= param.turnoff
%     treatrate=0;
% end

% treatnums = zeros(length(y),1);

% treatrate
% treatmat=1;
% t

% if treatrate ~= 0 && t >= param.treatswitch && param.treat100 ==0 && param.treatpercent==0
%     % What number of treatments are given to each category?
% %     test='wrong1'
%     treatnums = calc_treat(y,treatmat,treatrate,param.lookup);
% elseif treatrate~=0 && t >= 2015+121/365 && t < param.treatswitch && param.treat100 ==0 && param.treatpercent==0 && param.treatreal==1
% %    test='wrong2'
%    treatnums = calc_treat_data(y,t,param.lookup,param.idurun); 
% elseif treatrate~=0 && t >= 2015+121/365 && t < param.treatswitch && param.treat100 ==0 && param.treatpercent==0 && param.treatreal==0
%    treatnums = calc_treat(y,treatmat,treatrate,param.lookup);
%     
% elseif treatrate~=0 && param.treat100 == 1 && t >= param.treatswitch && t < 2018 && param.treatpercent==0%t >= 2015+121/365 && t < 2016+121/365
% %    test='correct'
%    treatnums = calc_treat_few(y,treatrate,param.lookup,param.idurun);
% elseif treatrate~=0 && param.treatpercent == 1 && t >= param.treatswitch && param.treat100==0
%    treatnums = calc_treat_percent(y,treatrate,param.lookup,param.idurun);
% end    


        prev_tot = 100*sum(y(inf))/sum(y);
        prev_gen = 100*sum(y(inf & ~ idu))/sum(y(~idu));
        prev_idu = 100*sum(y(idu & inf))/sum(y(idu));
        prev_youngadult = 100*sum(y(youngadult & inf))/sum(y(youngadult));
        prev_adult = 100*sum(y(adult & inf))/sum(y(adult));
        prev_oldadult = 100*sum(y(oldadult & inf))/sum(y(oldadult));
        prev_young = 100*sum(y(young & inf))/sum(y(young));

        prev_tot_m = 100*sum(y(inf & male))/sum(y(male));
        prev_idu_m = 100*sum(y(idu & inf & male))/sum(y(idu & male));
        prev_youngadult_m = 100*sum(y(youngadult & inf & male))/sum(y(youngadult & male));
        prev_adult_m = 100*sum(y(adult & inf & male))/sum(y(adult & male));
        prev_oldadult_m = 100*sum(y(oldadult & inf & male))/sum(y(oldadult & male));
        prev_young_m = 100*sum(y(young & inf & male))/sum(y(young & male));

        prev_tot_f = 100*sum(y(inf & female))/sum(y(female));
        prev_idu_f = 100*sum(y(idu & inf & female))/sum(y(idu & female));
        prev_youngadult_f = 100*sum(y(youngadult & inf & female))/sum(y(youngadult & female));
        prev_adult_f = 100*sum(y(adult & inf & female))/sum(y(adult & female));
        prev_oldadult_f = 100*sum(y(oldadult & inf & female))/sum(y(oldadult & female));
        prev_young_f = 100*sum(y(young & inf & female))/sum(y(young & female));

        mort_hcv = param.mu5*sum(y(dc)) + param.mu6*sum(y(hcc));
        mort_idu = param.nu1*sum(y(idu & youngadult));

        sus_tot = sum(y(sus));
        sus_old = sum(y(sus & ~(young | youngadult)));
        sus_young = sum(y(sus & (young | youngadult)));
        sus_idu = sum(y(sus & idu));
        sus_idu_old = sum(y(sus & idu & ~(young | youngadult)));
        sus_idu_young = sum(y(sus & idu & (young | youngadult)));
        pop_tot = sum(y);

        pop_mild = sum(y(mild));
        pop_mod = sum(y(moderate));
        pop_cc = sum(y(cc));
        pop_dc = sum(y(dc));
        pop_hcc = sum(y(hcc));
        
        %need to add susceptible and mild or mod or cc to give them different QALY weights

        inc_gen = 100*(pi_old*sus_old + pi_young*sus_young)/sus_tot;
        inc_idu = 100*(pi_y_old*sus_idu_old + pi_y_young*sus_idu_young)/sus_idu;
%         inc_tot = 100*(pi_all*sus_tot + pi_y*sus_idu)/sus_tot;
        inc_tot = 100*(pi_old*sus_old + pi_young*sus_young + ...
            pi_y_old*sus_idu_old + pi_y_young*sus_idu_young)/sus_tot;
        inc_young_idu = 100*(pi_y_young);
        inc_old_idu = 100*(pi_y_old);
        
        new_inf = pi_old*sus_old + pi_young*sus_young + ...
            pi_y_old*sus_idu_old + pi_y_young*sus_idu_young;
%         new_inf = y(812);

        idu_pop = sum(y(idu));
        idu_f = sum(y(idu & ~male));
        idu_former = sum(y(iduex));
        idu_ever = sum(y(iduev2));
        idu_young = sum(y(idu & young));
        idu_youngadult = sum(y(idu & youngadult));
        idu_adult = sum(y(idu & adult));
        idu_oldadult = sum(y(idu & oldadult));
        iduev_young = sum(y(iduev2 & young));
        iduev_youngadult = sum(y(iduev2 & youngadult));
        iduev_adult = sum(y(iduev2 & adult));
        iduev_oldadult = sum(y(iduev2 & oldadult));
        iduev_noy = sum(y(~young & iduev2));

        youngpop = sum(y(young)); 
        yapop = sum(y(youngadult)); 
        adultpop = sum(y(adult)); 
        oldpop = sum(y(oldadult));
        totpop = sum(y);

        youngmale = sum(y(young & male)); 
        yamale = sum(y(youngadult & male)); 
        adultmale = sum(y(adult & male)); 
        oldmale = sum(y(oldadult & male));
        totmale = sum(male);

        prevyoungidu = 100*sum(y(inf & idu & young))/sum(y(young & idu));
        prevyaidu = 100*sum(y(inf & idu & youngadult))/sum(y(youngadult & idu));
        prevadultidu = 100*sum(y(inf & idu & adult))/sum(y(adult & idu));
        prevoldidu = 100*sum(y(inf & idu & oldadult))/sum(y(oldadult & idu));
        prev_exidu = 100*sum(y(inf & iduex))/sum(y(iduex));
        
        
        treated = Y(i,811); %y(811);
        treatedidu = 0; %sum(treatnums(idu)'.*y(idu)); % this is incorrect, leave as placeholder
        
        prev_tot_f_noy = 100*sum(y(inf & female & ~young))/sum(y(female & ~young));
        prev_tot_m_noy = 100*sum(y(inf & male & ~young))/sum(y(male & ~young));
        prev_tot_noy = 100*sum(y(inf & ~young))/sum(y(~young));
        prev_idu_noy = 100*sum(y(inf & idu & ~young))/sum(y(idu & ~young));
        
        % new ones
        prev_evidu_noy = 100*sum(y(inf & iduev2 & ~young))/sum(y(iduev2 & ~young));
        prev_30s = 100*sum(y(inf & adult30s))/sum(y(adult30s));
        prev_40s = 100*sum(y(inf & adult40s))/sum(y(adult40s));
        
        prev_age1 = 100*sum(y(inf & age1))/sum(y(age1));
        prev_age2 = 100*sum(y(inf & age2))/sum(y(age2));
        prev_age3 = 100*sum(y(inf & age3))/sum(y(age3));
        prev_age4 = 100*sum(y(inf & age4))/sum(y(age4));
        prev_age5 = 100*sum(y(inf & age5))/sum(y(age5));
        prev_age6 = 100*sum(y(inf & age6))/sum(y(age6));
        prev_age7 = 100*sum(y(inf & age7))/sum(y(age7));
        prev_age8 = 100*sum(y(inf & age8))/sum(y(age8));
        
        prev_age1m = 100*sum(y(inf & age1 & male))/sum(y(age1 & male));
        prev_age2m = 100*sum(y(inf & age2 & male))/sum(y(age2 & male));
        prev_age3m = 100*sum(y(inf & age3 & male))/sum(y(age3 & male));
        prev_age4m = 100*sum(y(inf & age4 & male))/sum(y(age4 & male));
        prev_age5m = 100*sum(y(inf & age5 & male))/sum(y(age5 & male));
        prev_age6m = 100*sum(y(inf & age6 & male))/sum(y(age6 & male));
        prev_age7m = 100*sum(y(inf & age7 & male))/sum(y(age7 & male));
        prev_age8m = 100*sum(y(inf & age8 & male))/sum(y(age8 & male));
        
        prev_age1f = 100*sum(y(inf & age1 & female))/sum(y(age1 & female));
        prev_age2f = 100*sum(y(inf & age2 & female))/sum(y(age2 & female));
        prev_age3f = 100*sum(y(inf & age3 & female))/sum(y(age3 & female));
        prev_age4f = 100*sum(y(inf & age4 & female))/sum(y(age4 & female));
        prev_age5f = 100*sum(y(inf & age5 & female))/sum(y(age5 & female));
        prev_age6f = 100*sum(y(inf & age6 & female))/sum(y(age6 & female));
        prev_age7f = 100*sum(y(inf & age7 & female))/sum(y(age7 & female));
        prev_age8f = 100*sum(y(inf & age8 & female))/sum(y(age8 & female));
        
        prev_age1p = 100*sum(y(inf & age1 & idu))/sum(y(age1 & idu));
        prev_age2p = 100*sum(y(inf & age2 & idu))/sum(y(age2 & idu));
        prev_age3p = 100*sum(y(inf & age3 & idu))/sum(y(age3 & idu));
        prev_age4p = 100*sum(y(inf & age4 & idu))/sum(y(age4 & idu));
        prev_age5p = 100*sum(y(inf & age5 & idu))/sum(y(age5 & idu));
        prev_age6p = 100*sum(y(inf & age6 & idu))/sum(y(age6 & idu));
        prev_age7p = 100*sum(y(inf & age7 & idu))/sum(y(age7 & idu));
        prev_age8p = 100*sum(y(inf & age8 & idu))/sum(y(age8 & idu));
        prev_age456789p = 100*sum(y(inf & older25 & idu))/sum(y(older25 & idu));
        

        store = [prev_tot; prev_idu; prev_youngadult; prev_adult; prev_oldadult; ... %5
            mort_hcv; mort_idu; sus_tot; sus_idu; inc_gen; ... %10
            inc_idu; inc_tot; new_inf; pop_tot; prev_young; ... %15
            prev_tot_m; prev_idu_m; prev_youngadult_m; prev_adult_m; prev_oldadult_m;... %20
            prev_young_m; prev_tot_f; prev_idu_f; prev_youngadult_f; prev_adult_f;... %25
            prev_oldadult_f; prev_young_f; prev_gen; pop_mild; pop_mod; ... %30
            pop_cc; pop_dc; pop_hcc; treated; treatedidu;... %35
            idu_pop; idu_former; idu_ever; idu_young; idu_youngadult;... %40
            idu_adult; idu_oldadult; iduev_young; iduev_youngadult; iduev_adult;...%45
            iduev_oldadult; youngpop; yapop; adultpop; oldpop;...%50
            totpop; youngmale; yamale; adultmale; oldmale;...%55
            totmale; prevyoungidu; prevyaidu; prevadultidu; prevoldidu;...%60 
            prev_tot_f_noy; prev_tot_m_noy; prev_tot_noy; prev_idu_noy; iduev_noy; ... %65
            idu_f; prev_age1; prev_age2; prev_age3; prev_age4; ... % 70
            prev_age5; prev_age6; prev_age7; prev_age8; prev_age1m;... % 75
            prev_age2m; prev_age3m; prev_age4m; prev_age5m; prev_age6m;... % 80
            prev_age7m; prev_age8m; prev_age1f; prev_age2f; prev_age3f;... %85
            prev_age4f; prev_age5f; prev_age6f; prev_age7f; prev_age8f;... %90
            prev_age1p; prev_age2p; prev_age3p; prev_age4p; prev_age5p;... %95
            prev_age6p; prev_age7p; prev_age8p; prev_age456789p; prev_exidu;... %100 
            inc_young_idu; inc_old_idu; prev_evidu_noy; prev_30s; prev_40s]; %105
        
        var(:,i) = store;
    end

end