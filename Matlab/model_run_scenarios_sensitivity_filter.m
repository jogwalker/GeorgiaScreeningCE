%%%====================================================================%%%
% Georgia HCV transmission
function model_run_scenarios_sensitivity_filter

model_run_fullout_script % update to Feb data

% %  saved matrix with just the 76 parameter sets to run
% load('../mat/finalparam_high.mat')
% load('../R/filtered_param_list.mat')
% paramout = paramout(filteredparams.(1),:);
% save('paramout_filter.mat','paramout');

load('../mat/paramout_filter.mat');

empt = zeros([105 1247 size(paramout,1)]);

% do this not as a loop over scenarios

%% 
% 
% % 
% out_treat_350 = empt;
% for i = 1:size(paramout,1)
%     extras = paramout(i,:);
%     temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'normal'}),4200,char({'basecase'})); 
%     if size(temp) == size(out_treat_350(:,:,i))
%         out_treat_350(:,:,i) = temp; 
%     end
% end
% 
% save('scenarios_treat350_2024March_filter.mat','out_treat_350');
% 
% disp('saved out_treat_350')
% % 
% 
out_treat_700 = empt;
for i = 1:size(paramout,1)
    extras = paramout(i,:);
    temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'normal'}),8400,char({'basecase'})); 
    if size(temp) == size(out_treat_700(:,:,i))
        out_treat_700(:,:,i) = temp; 
    end
end

save('scenarios_treat700_2024March_filter.mat','out_treat_700');

disp('saved out_treat_700')
% 
% 



% baseline 

out_baseline = empt;
for i = 1:size(paramout,1)
    extras = paramout(i,:);
    temp = model_run_fullout_mex(extras,char({'baseline'}),char({'normal'}),0,char({'basecase'})); %treatrate 0 after - doesn't matter no treatment
    if size(temp) == size(out_baseline(:,:,i))
        out_baseline(:,:,i) = temp; 
    end
end

save('scenarios_TAG_baseline_2024March_filter.mat','out_baseline');

disp('saved out_baseline')

% baseline_treatasusual - follow with 1000

out_treat1000 = empt;
for i = 1:size(paramout,1)
    extras = paramout(i,:);
    temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'normal'}),12000,char({'basecase'}));  % treatrate 1000/month going forward
    if size(temp) == size(out_treat1000(:,:,i))
        out_treat1000(:,:,i) = temp; 
    end
end

save('scenarios_TAG_treat1000_2024March_filter.mat','out_treat1000');

disp('saved out_treat1000')


% stop now


out_stopnow = empt;
for i = 1:size(paramout,1)
    extras = paramout(i,:);
    temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'stopnow'}),0,char({'basecase'}));  %treatrate 0 after - doesn't matter no treatment
    if size(temp) == size(out_stopnow(:,:,i))
        out_stopnow(:,:,i) = temp; 
    end
end

save('scenarios_TAG_stopnow_2024March_filter.mat','out_stopnow');

disp('saved out_stopnow')






end






%%% 
