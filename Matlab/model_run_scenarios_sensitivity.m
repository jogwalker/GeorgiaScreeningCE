%%%====================================================================%%%
% Georgia HCV transmission
function model_run_scenarios_sensitivity

model_run_fullout_script


load('../mat/paramout_filter.mat')

empt = zeros([105 1247 size(paramout,1)]);

% do this not as a loop over scenarios

%% 
% 
% 
out_basecase = empt;
for i = 1:size(paramout,1)
    extras = paramout(i,:);
    temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'stopnow'}),4200,char({'basecase'})); 
    if size(temp) == size(out_basecase(:,:,i))
        out_basecase(:,:,i) = temp; 
    end
end

save('scenarios_remove_basecase_filter2.mat','out_basecase');

disp('saved basecase')

out_centralized = empt;
for i = 1:size(paramout,1)
    extras = paramout(i,:);
    temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'stopnow'}),4200,char({'centralized'})); 
    if size(temp) == size(out_centralized(:,:,i))
        out_centralized(:,:,i) = temp; 
    end
end

save('scenarios_remove_centralized_filter2.mat','out_centralized');

disp('saved centralized')

out_decentralized = empt;
for i = 1:size(paramout,1)
    extras = paramout(i,:);
    temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'stopnow'}),4200,char({'decentralized'})); 
    if size(temp) == size(out_decentralized(:,:,i))
        out_decentralized(:,:,i) = temp; 
    end
end

save('scenarios_remove_decentralized_filter2.mat','out_decentralized');

disp('saved decentralized')

out_PHC = empt;
for i = 1:size(paramout,1)
    extras = paramout(i,:);
    temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'stopnow'}),4200,char({'PHC'})); 
    if size(temp) == size(out_PHC(:,:,i))
        out_PHC(:,:,i) = temp; 
    end
end

save('scenarios_remove_PHC_filter2.mat','out_PHC');

disp('saved PHC')

out_GHRN = empt;
for i = 1:size(paramout,1)
    extras = paramout(i,:);
    temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'stopnow'}),4200,char({'GHRN'})); 
    if size(temp) == size(out_GHRN(:,:,i))
        out_GHRN(:,:,i) = temp; 
    end
end

save('scenarios_remove_GHRN_filter2.mat','out_GHRN');

disp('saved GHRN')

out_HCVprovider = empt;
for i = 1:size(paramout,1)
    extras = paramout(i,:);
    temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'stopnow'}),4200,char({'HCVprovider'})); 
    if size(temp) == size(out_HCVprovider(:,:,i))
        out_HCVprovider(:,:,i) = temp; 
    end
end

save('scenarios_remove_HCVprovider_filter2.mat','out_HCVprovider');

disp('saved HCV provider')


% 
% % 
% out_treat_700 = empt;
% for i = 1:size(paramout,1)
%     extras = paramout(i,:);
%     temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'normal'}),8400); 
%     if size(temp) == size(out_treat_700(:,:,i))
%         out_treat_700(:,:,i) = temp; 
%     end
% end
% 
% save('scenarios_treat700_2023.mat','out_treat_700');
% 
% disp('saved out_treat_700')
% % 
% % 
% 
% 
% 
% % baseline 
% 
% out_baseline = empt;
% for i = 1:size(paramout,1)
%     extras = paramout(i,:);
%     temp = model_run_fullout_mex(extras,char({'baseline'}),char({'normal'}),0); %treatrate 0 after - doesn't matter no treatment
%     if size(temp) == size(out_baseline(:,:,i))
%         out_baseline(:,:,i) = temp; 
%     end
% end
% 
% save('scenarios_TAG_baseline_2023.mat','out_baseline');
% 
% disp('saved out_baseline')
% 
% % baseline_treatasusual - follow with 1000
% 
% out_treat1000 = empt;
% for i = 1:size(paramout,1)
%     extras = paramout(i,:);
%     temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'normal'}),12000); % treatrate 1000/month going forward
%     if size(temp) == size(out_treat1000(:,:,i))
%         out_treat1000(:,:,i) = temp; 
%     end
% end
% 
% save('scenarios_TAG_treat1000_2023.mat','out_treat1000');
% 
% disp('saved out_treat1000')
% 
% 
% % stop now
% 
% 
% out_stopnow = empt;
% for i = 1:size(paramout,1)
%     extras = paramout(i,:);
%     temp = model_run_fullout_mex(extras,char({'treat_scaleup'}),char({'stopnow'}),0); %treatrate 0 after - doesn't matter no treatment
%     if size(temp) == size(out_stopnow(:,:,i))
%         out_stopnow(:,:,i) = temp; 
%     end
% end
% 
% save('scenarios_TAG_stopnow_2023.mat','out_stopnow');
% 
% disp('saved out_stopnow')






end






%%% 
