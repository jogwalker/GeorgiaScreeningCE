%%%====================================================================%%%
% Georgia HCV transmission

function out = model_run_fullout(sampled,scenario,runtype,treatrate,remove)

tSpan = [1900:0.5:2014.5 2015:(3.65/365):2023.4 2023.5:0.1:2041];

%% Define parameters
param = sitf_param480(scenario,tSpan,sampled,runtype,treatrate,remove);

%% Define initial conditions
y = zeros(1,length(param.lookup)+1); 
pop = 4000000;
suscep = param.lookup(param.lookup(:,5)== 1 & param.lookup(:,3)==1 & param.lookup(:,1)==1,6);
infect = param.lookup(param.lookup(:,5)== 2 & param.lookup(:,3)==1 & param.lookup(:,1)==1,6);

prev = 0; 

y(suscep) = pop*1/param.p*(1-prev)*0.5;
y(infect) = pop*1/param.p*prev*0.5;


%% Run Models
% options = odeset('RelTol',1e-4,'AbsTol',1e-4);
options = odeset('RelTol',1e-4,'AbsTol',1e-4,'NonNegative',1:length(y));
[~,Y1] = ode45(@sitf,tSpan,y,options,param);
out = modeloutput(param,Y1,tSpan);

end
