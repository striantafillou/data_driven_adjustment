function isind  = is_independent(x, y, cond, data, thresdep, test)
isind=true;
switch test
    case 'dsep'
        pvalue=dseparated(data, x, y, cond);
    case 'fisher'
        pvalue=fisherd(x, y, cond, data);
end
if pvalue<thresdep;isind=false; end
end
