function [zs, cond] = R1BuildGetZs(out, thresdep, thresind, full)

%out = R1BuildRunTests(data, x1, x2, y, nobs, test);
% test conditions 

% (i) w1 not ⫫ y | z ∪ {x2}
% (ii) w1 ⫫ y | z ∪ {x1, x2}
% (iii) w2 not ⫫ y | z ∪ {x1}
% (iv) w2 ⫫ y | z ∪ {x1, x2}

condR2 = true(size(out.w1,1),1);
if full
    condR2 = out.pvalsR2(1)<thresdep && out.pvalsR2(2)<thresdep;
end
cond  = out.pvals(:, 1)<thresdep & out.pvals(:, 2)>thresind & ...
    out.pvals(:, 3)<thresdep & out.pvals(:, 4)>thresind;
cond = cond&condR2;
zs = unique(out.zbins(cond, :), 'rows');

end