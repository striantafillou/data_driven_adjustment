function pvalue = get_pvalue(x, y, cond, data, test)
switch test
    case 'dsep'
        pvalue=dseparated(data, x, y, cond);
    case 'fisher'
        pvalue=fisherd(x, y, cond, data);
end
end