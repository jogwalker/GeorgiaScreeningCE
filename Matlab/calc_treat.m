%%%====================================================================%%%
% Georgia HCV transmission
% Calculate number of treatments for each group at a given time point
% updated to cap treatments at 80% per month

function treatnums = calc_treat(y,treatmat,treatrate,lookup)

    cap = 10;  

    infelig = lookup(:,5)==2 & lookup(:,1)<=4;
    treatnums=0.5*infelig; % placeholder
    if treatmat == -1;
        infelig = lookup(:,5)==2 & lookup(:,1)<=4 & lookup(:,3)~=2;
    end
    
    infcount = sum(y(infelig));
    
    if treatmat == 0 || treatmat == -1;
        if treatrate < cap*infcount % monthly treatment rate
            proportion = (treatrate)/infcount; % treat < 80% proportion
            treatnums1 = proportion; 
            treatnums = treatnums1*infelig.*y(1:810); 
        else % if monthly treatment proportion is > 80%
            treatnums = cap*infelig.*y(1:810);  % treat 80% 
        end
    end
    

    
    if treatmat == 2380;
       infeligtarget = lookup(:,5)==2 & lookup(:,1)==3;
       infelignottarget = lookup(:,5)==2 & (lookup(:,1)<3 | lookup(:,1)==4);
       infcounttarget = sum(y(infeligtarget));
       infcountnottarget = sum(y(infelignottarget));
       
       if treatrate >= 0.8*infcounttarget
            treatnumstarget2 = 0.8*infeligtarget;
       else
            treatnumstarget2 = (treatrate/infcounttarget)*infeligtarget;
       end
          
       used = sum(treatnumstarget2.*y(1:810));
       treatnums1 = max([0 (treatrate - used)])/infcountnottarget;
       treatnumsnottarget = (min([cap treatnums1]))*infelignottarget;
       
       treatnums = (treatnumstarget2 + treatnumsnottarget).*y(1:810);

    end
    
    
    if treatmat == 2;
       infeligidu = lookup(:,5)==2 & lookup(:,1)<=4 & lookup(:,3)==2;
       infelignotidu = lookup(:,5)==2 & lookup(:,1)<=4 & lookup(:,3)~=2;
       infcountidu = sum(y(infeligidu));
       infcountnotidu = sum(y(infelignotidu));
       tocount = infcountidu + infcountnotidu; 
       proportion = treatrate/(2*infcountidu + infcountnotidu);
        
       if proportion < cap
            treatnums1 = proportion;
            treatnumsidu = 2*treatnums1;
            treatnumsidu2 = (min([cap treatnumsidu]))*infeligidu;
            treatnumsnonidu = (min([cap treatnums1]))*infelignotidu;
            treatnums = (treatnumsidu2 + treatnumsnonidu).*y(1:810);
        else
            treatnums = cap*(infeligidu + infelignotidu).*y(1:810); 
       end
    end
    
    
end

    
    %     
%     if treatmat == 98;
%         infelig98 = lookup(:,5)==2 & lookup(:,1)==3;
%         infcount98 = sum(y(infelig98));
%         infelig2 = lookup(:,5)==2 & lookup(:,1)<3;
%         infcount2 = sum(y(infelig2));
%         proportion98 = treatrate*0.98/infcount98; 
%         proportion2 = treatrate*0.02/infcount2;
%         proportion98b = min([1 proportion98]);
%         proportion2b = min([1 proportion2]);
%         treatnums98 = -(log(1-(proportion98b)));
%         treatnums98b = (min([1 treatnums98]))*infelig98;
%         treatnums2 = -(log(1-(proportion2b)));
%         treatnums2b = (min([1 treatnums2]))*infelig2;
%         treatnums = treatnums2b + treatnums98b;
%     end
    
%     if treatmat == 3;
%        infeligidu = lookup(:,5)==2 & lookup(:,1)<4 & lookup(:,3)==2;
%        infelignotidu = lookup(:,5)==2 & lookup(:,1)<4 & lookup(:,3)~=2;
%        infcountidu = sum(y(infeligidu));
%        infcountnotidu = sum(y(infelignotidu));
%         tocount = infcountidu + infcountnotidu; % now give additional to PWID    
%        if treatrate < tocount
%             proportion = treatrate/(3*infcountidu + infcountnotidu);
%             treatnums1 = proportion;
%             treatnumsidu = 3*treatnums1;
%             treatnumsidu2 = (min([cap treatnumsidu]))*infeligidu;
%             treatnumsnonidu = (min([cap treatnums1]))*infelignotidu;
%             treatnums = treatnumsidu2 + treatnumsnonidu;
%         else
%             treatnums = cap*(infeligidu + infelignotidu); 
%        end
%     end
%     
%     if treatmat == 4;
%        infeligidu = lookup(:,5)==2 & lookup(:,1)<4 & lookup(:,3)==2;
%        infelignotidu = lookup(:,5)==2 & lookup(:,1)<4 & lookup(:,3)~=2;
%        infcountidu = sum(y(infeligidu));
%        infcountnotidu = sum(y(infelignotidu));
%         tocount = infcountidu + infcountnotidu; % now give additional to PWID    
%        if treatrate < tocount
%             proportion = treatrate/(4*infcountidu + infcountnotidu);
%             treatnums1 = proportion;
%             treatnumsidu = 4*treatnums1;
%             treatnumsidu2 = (min([cap treatnumsidu]))*infeligidu;
%             treatnumsnonidu = (min([cap treatnums1]))*infelignotidu;
%             treatnums = treatnumsidu2 + treatnumsnonidu;
%         else
%             treatnums = cap*(infeligidu + infelignotidu); 
%        end
%     end
    
%     if treatmat == 23;
%        infeligtarget = lookup(:,5)==2 & lookup(:,1)<4 & lookup(:,1)==3;
%        infelignottarget = lookup(:,5)==2 & lookup(:,1)<4 & lookup(:,3)~=2;
%        infcounttarget = sum(y(infeligtarget));
%        infcountnottarget = sum(y(infelignottarget));
% %        tocount = (2*infcountidu + infcountnotidu); 
%         tocount = infcounttarget + infcountnottarget; 
%        
%        if treatrate < tocount
%            proportion = treatrate/(2*infcounttarget + infcountnottarget);
%             treatnums1 = proportion;%-(log(1-(proportion)));
%             treatnumstarget = 2*treatnums1;
%             treatnumstarget2 = (min([0.8 treatnumstarget]))*infeligtarget;
%             treatnumsnottarget = (min([0.8 treatnums1]))*infelignottarget;
%             treatnums = treatnumstarget2 + treatnumsnottarget;
%         else
%             treatnums = 0.8*(infeligtarget + infelignottarget); 
%         end
%        %%% still might be a problem if 2a + b >= treatrate but wouldn't be
%        %%% without targeting? except at low rates will probably work out to
%        %%% be 1 anyway
%     end
%     
    
%     if treatmat == 2280;
%        infeligtarget = lookup(:,5)==2 & lookup(:,1)<4 & lookup(:,1)==2;
%        infelignottarget = lookup(:,5)==2 & lookup(:,1)<4 & lookup(:,1)~=2;
%        infcounttarget = sum(y(infeligtarget));
%        infcountnottarget = sum(y(infelignottarget));
%         tocount = infcounttarget + infcountnottarget; 
%         
%        if treatrate < tocount
%             treatnumstarget2 = 0.8*infeligtarget;
%             used = infcounttarget*0.8;
%             treatnums1 = (treatrate - used)/tocount;
%             treatnumsnottarget = (min([cap treatnums1]))*infelignottarget;
%             treatnums = treatnumstarget2 + treatnumsnottarget;
%         else
%             treatnums = cap*(infeligtarget + infelignottarget); 
%         end
% 
%     end
    

    
    
    % treatmatnums = treatmat.*treatrate;
    % % problem here because pre-allocate even when we don't know how many
    % % are in each group, so a lot of treatments don't get used

    % treatnums = treatnumloop(y,inf2,lookup,treatmatnums);
 
    % % if the scenario is a non-IDU treatment, then IDUs can be treated if
    % % they run out of others to treat. if NaN in matrix.
    % if any(isnan(treatmat(2,:)))
    %     allidu = lookup(lookup(:,3)==2,6);
    %     given = sum(treatnums(:));
    %     avail = sum(treatmatnums(:));
    %     if given < avail
    %         idutreats = avail - given;
    %         treatmatnew = [0 0 0 0 0;
    %                        1/3 1/3 1/3 0 0;
    %                        0 0 0 0 0]; % not decompensated or hcc
    %         treatmatnumsidu = treatmatnew.*idutreats; 
    %         treatnumsidu = treatnumloop(y,allidu,lookup,treatmatnumsidu);
    %         treatnums = treatnums + treatnumsidu;
    %     end
    % end 
% end

% function treatnums = treatnumloop(y,inf2,lookup,treatmatnums)
%     
%     treatnums = zeros(length(y),1);
%         
%     for i = 1:length(inf2);
%         ind2 = inf2(i);
%         dis = lookup(lookup(:,6)==ind2,1);
%         idu = lookup(lookup(:,6)==ind2,3);
%         allocated = treatmatnums(idu,dis);
%         agesex = lookup(:,1)==dis & lookup(:,3)==idu & inf;
%         allocated2 = y(ind2)*allocated/sum(y(agesex));
%         
%         if y(ind2) < allocated2
%             treatnums(ind2) = y(ind2);
%         else
%             treatnums(ind2) = allocated2;
%         end
%     end
% 
%     % if sum(treatnums) < treatrate)
%     %     fprintf('total treatnums',sum(treatnums))
%     % end
%     
%     treatnums(isnan(treatnums)) = 0;
% 
% end
