function out = R1BuildRunTests(data, x1, x2, y, nobs, test, full)

if ~exist('full')
    full= false;
end
% for dsep, data = B_skel
   % number of covariates W: nobs-3, K: cardinality of Z
   w=1:nobs-3;
   nW = length(w); maxK=nobs-5;
   fprintf('maxK=%d\n', maxK)
   % number of combinations w1, w2: n
   maxNumSets = nW*(nW-1)*getMaxNumberOfCondSets(nW-2,maxK);
   %disp(maxNumSets)
   out.zbins = zeros(maxNumSets, nobs);
   out.w1 = zeros(maxNumSets, 1);
   out.w2 = zeros(maxNumSets, 1);
   out.Zs = cell(maxNumSets, 1);
   out.pvals = zeros(maxNumSets, 4);
   
    count = 0;
    % Loop over all ordered pairs w1, w2 from v (distinct)
    for i = 1:nW
        for j = 1:nW
            if i == j
                continue;
            end
            w1 = w(i);
            w2 = w(j);
          %  fprintf('w1: %d w2: %d\n', w1, w2)

            for cardZ = 0:maxK
                %fprintf('Testing sets of cardinality %d\n',cardZ)
                if cardZ > maxK
                  continue;
                end
                allZs = getZsOfSizeCardZ(setdiff(w,[w1 w2]),cardZ);
                for iZ=1:size(allZs,1)
                    curZ = allZs{iZ};
                    count = count+1;
                    out.zbins(count, curZ)=1;
                    out.w1(count) = w1;
                    out.w2(count) = w2;
                    out.Zs{count} = curZ;
                    %fprintf('\t z = [%s] \n', num2str(curZ))
                    switch test 
                    case('dsep')
                        out.pvals(count, :) = buildPvalsDsep(data, x1, x2, y, w1, w2, curZ);
                        if full
                             out.pvalsR2(count,:)= buildPvalsR2Dsep(data, x1, x2, y, w1, w2, curZ);
                        end
                    case('fisher')
                        out.pvals(count, :) = buildPvals(data, x1, x2, y, w1, w2, curZ);
                        if full
                             out.pvalsR2(count, :) = buildPvalsR2(data, x1, x2, y, w1, w2, curZ);
                        end
                    end %end case
                end % end for i 
            end % end for card
        end % end for w2
    end % end for w1
%fprintf('%d\n', count)
end % end function


function n_max = getMaxNumberOfCondSets(n,K)

  % when having n covariates that could be in conditioning set and using
  % conditioning sets of up to size K, n_max is number of many conditioning 
  % sets I get when going through all of them
  
  if (K > n)
    K = n;
  end
  
  n_max = 1; % empty conditioning set
  
  for cardZ=1:K % size of conditioning set
    n_max = n_max + nchoosek(n,cardZ);
  end
end

% -----------------------------------------------------------------------------
function allZs = getZsOfSizeCardZ(W,cardZ)

  if (cardZ==0)
    allZs = cell(1);
  else
    allZs = nchoosek(W,cardZ);
    allZs = mat2cell(allZs, ones(size(allZs,1),1));
  end
end

function pvals = buildPvals(data, x1, x2, y, w1, w2, z)

% (i) w1 not ⫫ y | z ∪ {x2}

pvals(1) = fisherd(w1, y, z, data);

% (ii) w1 ⫫ y | z ∪ {x1, x2}
pvals(2) = fisherd(w1, y, [z, x1], data);

% (iii) w2 not ⫫ y | z ∪ {x1}
pvals(3) = fisherd(w2, y, [z, x1], data);

% (iv) w2 ⫫ y | z ∪ {x1, x2}
pvals(4) = fisherd(w2, y, [z, x1, x2], data);

end

function pvals = buildPvalsDsep(B_skel, x1, x2, y, w1, w2, z)

% data is  B_skel
% (ii) w1 not ⫫ y | z 

pvals(1) = dseparated(B_skel, w1, y, z);

% (ii) w1 ⫫ y | z ∪ {x1}
pvals(2) = dseparated(B_skel, w1, y, [z, x1]);

% (iii) w2 not ⫫ y | z ∪ {x1}
pvals(3) = dseparated(B_skel, w2, y, [z, x1]);

% (iv) w2 ⫫ y | z ∪ {x1, x2}
pvals(4) = dseparated(B_skel, w2, y, [z, x1, x2]);

end

function pvals = buildPvalsR2(data, x1, x2, y, w1, w2, z)

% (i) x1 ⫫ y | z 
pvals(1) = fisherd(x1, y, z, data);

% (ii) x2 ⫫ y | z ∪ {x1}
pvals(2) = fisherd(x2, y, [z x1], data);
end


function pvals = buildPvalsR2Dsep(B_skel, x1, x2, y, w1, w2, z)

% (i) x1 ⫫ y | z 
pvals(1) = dseparated(B_skel, x1, y, z);

% (ii) x2 ⫫ y | z ∪ {x1}
pvals(2) = dseparated(B_skel,x2, y, [z x1]);
end