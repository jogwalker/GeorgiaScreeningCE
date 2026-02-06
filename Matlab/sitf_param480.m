%%%====================================================================%%%
% Georgia HCV transmission
% Set parameters for ODE model (sitf.m) with 480 equations
% 4 infection categories: susceptible, infected, treated, failed treatment
% 5 disease progression, 4 age, 3 IDU, and 2 sex categories
% Includes reference to fit_pops.m and fit_prev.m to fit some parameters
% updated 18 October 2016 to take sampled parameters
% update 16 November to add additional age categories

function param = sitf_param480(scenario,tSpan,sampled,runtype,treatrate,remove)
%% Read in sampled parameters
pidu1 = sampled(1); % year injectors start
pidu2 = sampled(2); % year peak starts
pidu3 = pidu2+sampled(3); % year to stop increased recruitment rate & start 3rd year group
pidu4 = sampled(4); % phase2 multiplier
pidu5 = sampled(5); % phase3 divisor
phi2 = 1/sampled(6); %1/15 % rate of becoming ex-IDU (1/duration injecting)
pidu7 = 1/sampled(7); % duration of injecting in 30-49 age group
pidu8 =  1/sampled(8); % duration of injecting in 50+ age group
nu1 = sampled(9); % SMR death rate for PWIDs all ages
hcchr = sampled(10); % hcc hazard ratio svr
S = sampled(11);% pop recruit 
phi = sampled(12);%0.03;
beta = sampled(13); %0.03; 
theta = sampled(14); %0.25; 
gamma1a = sampled(15);
gamma2a = sampled(16);
chi1a = sampled(17);
mu4a = sampled(18);
mu5a = sampled(19);
mu6a = sampled(20);
osteff = sampled(21);
fpwid = sampled(22);
dchr = sampled(23);
betarecent = sampled(24);
betayear = sampled(25);
nspeff = sampled(26);
mixing = sampled(27);
nspextra = sampled(28);
nsp1 = sampled(29);
nsp2 = sampled(30);

% thetarecent = 1;
thetayoung = 1;
pidu10 = 1; % decrease duration of injecting

% thetachange = calcCov2([2002 2015],[theta theta],tSpan);
    

% Harm reduction parameters - reduction in risk due to intervention
ost_eff = osteff;
nsp_eff = nspeff; %nspeff;

% thetaYchange = calcCov2([2002 2015],[thetayoung thetayoung*thetarecent],tSpan);

nspother = [2002 2012;nsp1 nsp2];


%% Define parameters
% Aging rates
a1 = 1/15; % Rate of leaving age group 1/entering age group 2 
a1b = 1/3; % Rate of leaving 15-17 age group
a1c = 1/7; % Rate of leaving 18-24
a2b = 1/5; % Rate of leaving new age groups - 25-29,30-34,35-39,40-44,45-49,

% proportion of recruitment in each individual age group
pwidage = [0.02, 0.24, 0.62, 0.09, 0.02, 0.01, 0, 0, 0];

% Base death rates (from UN population prospects, estimates for 2010-2015)
mu_a = 0.0005;  
mu_b = 0.001;  
mu_c = 0.002; 
mu_d = 0.004; 
mu_e = 0.007; 
mu_f = 0.07; 
mu_g = 0.04;
% see evernote 13 march 2017 for explanation

% Age and sex specific death
mumat = [mu_a mu_b mu_b mu_b mu_c mu_c mu_d mu_e mu_f;
         mu_a mu_a mu_a mu_a mu_b mu_b mu_b mu_c mu_g];

% Progression rates
gamma1 = -log(1-gamma1a)/1; % None (F0->F1->F2) to moderate  % Smith 2015 IJDP
gamma2 = -log(1-gamma2a)/1; % Moderate to CC (F2-> F3->F4)  % Smith 2015 IJDP

chi = [-log(1-chi1a)/1 -log(1-chi1a)/1]; % CC to DC % Shepherd 2007 HTA
% chi = chi*5;
chi_svr = dchr*chi; % CC to DC for susceptible (treated) % Van der Meer 2012 (liver failure hazard ratio)
mu4 = [-log(1-mu4a)/1 -log(1-mu4a)/1]; % Progression CC or DC to HCC for infected % Shepherd 2007 HTA
% mu4 = mu4*5;
mu4_svr = hcchr*mu4; % Progression CC or DC to HCC for susceptible (treated) % Morgan 2013


% Additional death rate
% nu1; % Additional death rate IDU % Mathers 2013
mu5 = -log(1-mu5a)/1; % Additional death rate decompensated % Shepherd 2007 HTA
mu6 = -log(1-mu6a)/1; % Additional death rate HCC  % Shepherd 2007 HTA

% Treatment parameters
omega = 52/12; % Duration of treatment
alpha = [0.802 0.73; 0.89 0.862]; %intermediate calculation

%integrate cure rate ...
% fun = @(x)  0.5454*log(x) - 0.3431; % see treatment outcomes ITT excel sheet
% q = integral(fun,2,12);
% q/12 % 0.5518


q = 0.5; % Proportion of population female

% Age progression 
agemat =    [-a1 0 0 0 0 0 0 0 0;
                  a1 -a1b 0 0 0 0 0 0 0; 
                  0         a1b -a1c 0 0 0 0 0 0;
                  0 0                  a1c -a2b 0 0 0 0 0;
                  0 0 0                           a2b -a2b 0 0 0 0;
                  0 0 0 0                                    a2b -a2b 0 0 0;
                  0 0 0 0 0                                             a2b -a2b 0 0;
                  0 0 0 0 0 0                                                      a2b -a2b 0;
                  0 0 0 0 0 0 0                                                               a2b 0];





%% Fit annual births 

% Birth/Recruitment by age category and sex
% Assume all susceptible, non-IDU, non-cirrhotic
influxmat = [S*(1-q) 0 0 0 0 0 0 0 0;
             S*q 0 0 0 0 0 0 0 0];

%% Fit IDU recruitment rate
phi_m = phi*pwidage; % male
phi_f = fpwid*phi*pwidage; % female
phiage = [phi2 phi2 phi2 phi2 pidu7 pidu7 pidu7 pidu7 pidu8];

% IDU progression  female
idurecmatf = zeros([3 3 9]);
idurecmatm = zeros([3 3 9]);

for i = 1:length(pwidage)
    idurecmatf(:,:,i) = [-phi_f(i)     0               0;
                            phi_f(i)     -phiage(i)     0;
                            0     phiage(i) 0];
    idurecmatm(:,:,i) = [-phi_m(i)     0               0;
                            phi_m(i)     -phiage(i)     0;
                            0     phiage(i) 0];                     
end
                      




%% Scenarios affect treatment and OST/NSP

rate1 = 0;
rate2 = 0;
rate3 = 0; 
% treatmat1 = [0 0 0 0 0; 
%               0 0 0 0 0;
%               0 0 0 0 0];
% treatmat2 = [0 0 0 0 0; 
%               0 0 0 0 0;
%               0 0 0 0 0];          

treatbefore = 1; %placeholder to call treatment data
treatnow = 12000;%2100*12;

reducebeta = 1; 
idurun = 1;

% Treatment - integer inputs to calc_treat
treatmat1 = 1;  % placeholder
treatmat2 = 0; % placeholder
treatmatequal = 0;
treatmattargetIDU2x = 2;
% treatmattargetIDU3x = 3;
% treatmattargetIDU4x = 4;
treatmatnonIDU = -1;
% treatmatmod = 2280;
treatmatcirr = 2380;
HRscale = 99;
treat100 = 0;
treatpercent= 0;
treatswitch = 2024+91/365; %2023+60/365; %2022+60/365; %2021+32/366; %2017+335/365; %2019+305/365;
treatswitchlag = max(tSpan); %2020;
treatreal = 1;

timeOST = [2005];
covOST = [0];
timeNSP = [2002];
covNSP = [0];

timeOSTbase=[2005 2006 2007 2008 2009 2010 2011 2012 2013 2014 2015 2016 2017 2018];
covOSTbase=[8 130 285 552 1200 2118 2352 2523 4613 3968 4459 4775  8897 8258];
timeNSPbase=[1999 2006 2007 2008 2009 2010 2011 2012 2013 2014 2015 2016];
covNSPbase=[0 919 1126 1402 3768 4680 3434 7592 13253 31014 25423 30330];

% timeOSThalf=[2005 2006 2007 2008 2009 2010 2011 2012 2013 2014 2015 2016 2018 2019];
% covOSThalf=[8 130 285 552 1200 2118 2352 2523 4613 3968 4459 4775 4775 4775/2];
% timeNSPhalf = [1999 2006 2007 2008 2009 2010 2011 2012 2013 2014 2015 2016 2018 2019];
% covNSPhalf = [0 919 1126 1402 3768 4680 3434 7592 13253 31014 25423 30330 30330 30330/2];

% % leave with last value (no scaleup) because do scaleup in sitf to 75%
% timeOSTup=[2005 2006 2007 2008 2009 2010 2011 2012 2013 2014 2015 2016 2018 2019];
% covOSTup=[8 130 285 552 1200 2118 2352 2523 4613 3968 4459 4775 4775 4775]; 
% timeNSPup = [1999 2006 2007 2008 2009 2010 2011 2012 2013 2014 2015 2016 2018 2019];
% covNSPup = [0 919 1126 1402 3768 4680 3434 7592 13253 31014 25423 30330 30330 30330]; 
% 

switch scenario

    case 'baseline' % baseline NSP/OST
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        rate1 = 0;
        rate2 = 0;
        rate3 = rate2;
        
    case 'baseline_treatasusual' % update to include scale up after april 2016
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        rate1 = treatbefore;
        rate2 = treatnow;
        rate3 = rate2;
        treatmat1 = treatmat1;
        treatmat2 = treatmatequal;
        
    case 'covid_changes'
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        treatswitch = 2020;
        treatswitchlag = 2022+60/365;
        rate1 = treatbefore;
        rate2 = treatrate;
        rate3 = 0;
        treatmat1 = treatmat1;
        treatmat2 = treatmatequal;
        
    case 'treat_to9095'
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        rate1 = treatbefore;
        rate2 = 40329;
        rate3 = rate2;
        treatmat1 = treatmat1;
        treatmat2 = treatmatequal;
        
    case 'treat_scaleup'
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        rate1 = treatbefore;
        rate2 = treatrate;
        rate3 = rate2;
        treatmat1 = treatmat1;
        treatmat2 = treatmatequal; 
        treatswitch = treatswitch;
        
    case 'treat_scaleup_2xidu'
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        rate1 = treatbefore;
        rate2 = treatrate;
        rate3 = rate2;
        treatmat1 = treatmat1;
        treatmat2 = treatmattargetIDU2x;
        
    case 'treat_scaleup_noIDU'
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        rate1 = treatbefore;
        rate2 = treatrate;
        rate3 = rate2;
        treatmat1 = treatmat1;
        treatmat2 = treatmatnonIDU;
        idurun= 0;
        
    case 'treat_scaleup_2xcirr'
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        rate1 = treatbefore;
        rate2 = treatrate;
        rate3 = rate2;
        treatmat1 = treatmat1;
        treatmat2 = treatmatcirr;
        
    case 'treat_scaleup_lag'
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        rate1 = treatbefore;
        rate2 = treatnow;
        treatmat1 = treatmat1;
        treatmat2 = treatmatequal;
        rate3 = treatrate;
        
    case 'treat_hyp'
        treatreal = 0;
        rate1 = treatrate;
        rate2 = treatrate;
        rate3 = rate2;
        treatmat1 = treatmatequal;
        treatmat2 = treatmatequal;
        treatswitch = 2040;
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        
    case 'treat_scaleup_itt'
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        rate1 = treatbefore;
        rate2 = treatrate;
        rate3 = rate2;
        treatmat1 = treatmat1;
        treatmat2 = treatmatequal; 
        alpha = [0.626 0.517; 0.763 0.667]; % Proportion SVR with ITT
    
    case 'treat_scaleup_pp'
        timeOST=timeOSTbase;
        covOST=covOSTbase;
        timeNSP = timeNSPbase;
        covNSP = covNSPbase;
        rate1 = treatbefore;
        rate2 = treatrate;
        rate3 = rate2;
        treatmat1 = treatmat1;
        treatmat2 = treatmatequal; 
        alpha = [0.892 0.758; 0.986 0.964]; % with per protocol SVR rates
        
%     case 'baseline_treat_noIDU' 
%         timeOST=timeOSTbase;
%         covOST=covOSTbase;
%         timeNSP = timeNSPbase;
%         covNSP = covNSPbase;
%         rate1 = treatbefore;
%         rate2 = treatnow;
%         rate3 = rate2;
%         treatmat1 = treatmat1;
%         treatmat2 = treatmatnonIDU;
%         idurun = 0;
        
%     case 'baseline_2xcirr'
%         timeOST=timeOSTbase;
%         covOST=covOSTbase;
%         timeNSP = timeNSPbase;
%         covNSP = covNSPbase;
%         rate1 = treatbefore;
%         rate2 = treatnow;
%         rate3 = rate2;
%         treatmat1 = treatmat1;
%         treatmat2 = treatmatcirr;
           
%     case 'treat_asusual_2xidu'
%         timeOST=timeOSTbase;
%         covOST=covOSTbase;
%         timeNSP = timeNSPbase;
%         covNSP = covNSPbase;
%         rate1 = treatbefore;
%         rate2 = treatnow;
%         rate3 = rate2;
%         treatmat1 = treatmat1;
%         treatmat2 = treatmattargetIDU2x;

         
end

turnoff = max(tSpan);
elimpwid = max(tSpan);

switch runtype
    case 'normal'
        turnoff = max(tSpan);
        elimpwid = max(tSpan);
        
    case 'stopnow'
        turnoff = treatswitch;
        elimpwid = max(tSpan);
        
    case 'nopwid2015'
        turnoff = max(tSpan);
        elimpwid = 2015;
        
    case 'nopwid1985'
        turnoff = max(tSpan);
        elimpwid = 1985;
        
    case 'nopwid2000'
        turnoff = max(tSpan);
        elimpwid = 2000;     
end

ost = calcCov2(timeOST,covOST,tSpan);
nsp = calcCov2(timeNSP,covNSP,tSpan);

%%% Transition Matrices, from cols to rows
% Disease Progression susceptible
diseasemats =[0     0     0                   0              0;
              0     0     0                              0              0;
              0     0     -chi_svr(1)-mu4_svr(1)   0              0;
              0     0     chi_svr(1)                  -mu4_svr(1) 0;
              0     0     mu4_svr(1)                  mu4_svr(1)  0];
          
% Disease Progression infected
diseasemati =[-gamma1 0        0                      0          0;
              gamma1  -gamma2  0                      0          0;
              0             gamma2   -chi(1)-mu4(1)   0          0;
              0             0              chi(1)              -mu4(1) 0;
              0             0              mu4(1)             mu4(1)  0];
          
% Disease Progression susceptible old
diseasematsold =[0     0     0                   0              0;
              0     0     0                              0              0;
              0     0     -chi_svr(2)-mu4_svr(2)   0              0;
              0     0     chi_svr(2)                  -mu4_svr(2) 0;
              0     0     mu4_svr(2)                  mu4_svr(2)  0];
          
% Disease Progression infected old
diseasematiold =[-gamma1 0        0                      0          0;
              gamma1  -gamma2  0                      0          0;
              0             gamma2   -chi(2)-mu4(2)   0          0;
              0             0              chi(2)              -mu4(2) 0;
              0             0              mu4(2)              mu4(2)  0];
          
          
% Disease related death
muvec = [0 0 0 mu5 mu6];
% muvec = [0 0 0 0 0];

%%

m = 5;
p = 9;
r = 3;
w = 2;
neq = 3;

lookup = indexlist(m,p,r,w,neq);

%% Pre-define lookups

indDis_A = zeros([15,m,p,r,w]); % could figure out how these don't need to be hardcoded?
indAge_A = zeros([27,m,p,r,w]);
indIDU_A = zeros([9,m,p,r,w]);

for i=1:m;
    % age categories
    for j=1:p;
        % IDU categories
        for k=1:r;
            % sex categories
            for n=1:w;

           % disease progression index
            indDis_A(:,i,j,k,n) = lookup(lookup(:,2)==j & lookup(:,3)==k & lookup(:,4)==n ,6);
            
            % age progression index
            indAge_A(:,i,j,k,n) = lookup(lookup(:,1)==i & lookup(:,3)==k & lookup(:,4)==n,6);
            
            % IDU 
            indIDU_A(:,i,j,k,n) = lookup(lookup(:,1)==i & lookup(:,2)==j & lookup(:,4)==n,6);
            end
        end
    end
end        

I_all = lookup(lookup(:,5)==2,6);
I_young = lookup(lookup(:,5)==2 & lookup(:,2)<=4,6);
I_idu = lookup(lookup(:,3)==2 & lookup(:,5)==2,6);
I_idu_young = lookup(lookup(:,3)==2 & lookup(:,5)==2 & lookup(:,2)<=4,6);
N_idu = lookup(lookup(:,3)==2,6);
N_young = lookup(lookup(:,2)<=4,6);
N_idu_young = lookup(lookup(:,3)==2 & lookup(:,2)<=4,6);

%treat100 

param = struct('pidu1',pidu1,'pidu2',pidu2,'pidu3',pidu3,'pidu4',pidu4,'pidu5',pidu5,'phi2',phi2,...
    'pidu7',pidu7,'pidu8',pidu8,'nu1',nu1,'pidu10',pidu10,'S',S,'phi',phi,'beta',beta,'theta',theta,...
    'a1',a1,'a1b',a1b,'a1c',a1c,'a2b',a2b,'gamma1',gamma1,'gamma2',gamma2,'chi',chi,'chi_svr',chi_svr,...
    'mu4',mu4,'mu4_svr',mu4_svr,'mu5',mu5,'mu6',mu6,'omega',omega,'alpha',alpha,'ost_eff',ost_eff,...
    'nsp_eff',nsp_eff,'q',q,'agemat',agemat,'mumat',mumat,'influxmat',influxmat,'phi_m',phi_m,...
    'phi_f',phi_f,'idurecmatf',idurecmatf,'idurecmatm',idurecmatm,'idurun',idurun,...
    'rate1',rate1,'rate2',rate2,'rate3',rate3,'treatmat1',treatmat1,'nspextra',nspextra,'nspother',nspother,...
    'treatmat2',treatmat2,'treatswitchlag',treatswitchlag,'reducebeta',reducebeta,'turnoff',turnoff,'elimpwid',elimpwid,'ost',ost,...
    'nsp',nsp,'diseasemats',diseasemats,'diseasemati',diseasemati,'diseasematsold',diseasematsold,...
    'diseasematiold',diseasematiold,'muvec',muvec,'m',m,'p',p,'r',r,'w',w,'neq',neq,'lookup',lookup,...
    'indDis_A',indDis_A,'indAge_A',indAge_A,'indIDU_A',indIDU_A,'I_all',I_all,'I_idu',I_idu,'N_idu',N_idu,...
    'mixing',mixing,'thetayoung',thetayoung,'I_young',I_young,'I_idu_young',I_idu_young,'N_young',N_young,...
    'N_idu_young',N_idu_young,'pwidage',pwidage,'betarecent',betarecent,'betayear',betayear,'HRscale',HRscale,'treat100',treat100,'treatpercent',treatpercent,'treatswitch',treatswitch,'treatreal',treatreal,'remove',remove);

% which ones are actually needed?

end

function covOut = calcCov2(time,cov,tSpan)
% CALCCOV2 defines points of change according to time for later linear
% interpolation with interp1q
    covOut = [tSpan(1) time tSpan(end); 
              cov(1) cov cov(end)];
    covOut = covOut';
end