%%%====================================================================%%%
% Georgia HCV transmission
% Input defines num of disease progression, age, IDU, and sex categories,
% and num of infection states
% Create a lookup table for each dimension of the model variables

function lookup = indexlist(m,p,r,w,neq)
%% Create lookup table for indices
lookup = zeros([m*p*r*w*neq 6]);
lookup(:,6) = [1:length(lookup)]; 

counter = 0;
% disease categories
for i=1:m;
    % age categories
    for j=1:p;
        % IDU categories
        for k=1:r;
            % sex categories
            for n=1:w;
                % susc vs infected
                for eq=1:neq;
                    counter = counter+1;
                    lookup(counter,1) = i;
                    lookup(counter,2) = j;
                    lookup(counter,3) = k;
                    lookup(counter,4) = n;
                    lookup(counter,5) = eq;
                end
            end
        end
    end
end




end


% %% no of disease progression categories [i]
% % 1 = none/mild [1-48] 
% % 2 = moderate [49-96] 
% % 3 = compensated [97-144] 
% % 4 = decompensated [145-192]
% % 5 = HCC
% m; 
% %% no of age categories [j]
% % 1 = <15 [1-12,49-60,97-108,145-156] 
% % 2 = 15-29 [13-24,61-72,109-120,157-168] 
% % 3 = 30-49 [25-36,73-84,121-132,169-180] 
% % 4 = 50+ [37-48,85-96,133-144,181-192]
% p; 
% %% no of IDU categories [k]
% % 1 = non
% % [1-4,13-16,25-28,37-40,49-52,61-64,73-76,85-88,97-100,109-112,121-124,...
% % 133-136,145-148,157-160,169-172,181-184]
% % 2 = current 
% % [5-8,17-20,29-32,etc]
% % 3 = ex
% % [9-12,21-24,33-36,etc]
% r; 
% %% no of sex categories [w]
% % 1 = male [1-2,5-6,9-10,etc]
% % 2 = female [3-4,7-8,11-12,etc]
% w; 
% %% equations (written out)
% % 1 = s
% % 2 = i
% % 3 = t
% % 4 = f (failed treatment)
% neq;