function set= findMinimal(x, y, t, data, thresdep, thresind, test)
%fprintf('\t Finding minimal subset of set %s for (%d, %d)--------------\n', num2str(t), x, y)
set =nan;
found=false;
if isempty(t)
   % fprintf('\t \t Empty Set is minimal by default\n');
    found=true;
    set= t;
    return;
end
if testMinimality(t, x, y, t, data, thresdep, thresind, test)
   % fprintf('\t \t  Set [%s] is minimal\n', num2str(t))
    set = t;
    found=true;
    return;
else
    subsets = allSubsets(t);
    ind = 0; %not emptyset
    while ~found && ind <size(subsets, 1)-1
        ind=ind+1;
        if ~any(subsets(ind,:))
            curset =[];
        else
            curset = t(~~subsets(ind,:));
        end
       % fprintf('\t \t Testing minimality of subset %s\n', num2str(curset))
        if testMinimality(curset, x, y, t, data, thresdep,  thresind, test) %test if this is correct
          %  fprintf('\t \t subSet %s is a minimal subset of %s\n',num2str(curset), num2str(t));
            found=true;
            set = curset;
            return;
        end
    end % end while
end

end

