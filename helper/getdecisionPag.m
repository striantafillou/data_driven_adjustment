function decPag = getdecisionPag(pag, fcisets, x1, x2, y)
if pag(y, x2) ==2 ||  pag(y, x1)==2 % if x1<-*y or x2<-*y no effect, no set
    decPag = 2;
elseif pag(y, x2) ==3  || pag(y, x1) ==3 % else if x1->y or x2->y
    if ~isempty(fcisets) % causal effect, set
        decPag = 1;
    else  % causal effect, maybe %
        decPag = 0;
    end
elseif pag(y, x2) ==1  || pag(y, x1) ==1 % % maybe
     decPag = 0;
elseif pag(y, x2) ==0  && pag(y, x1) ==0 % no effect, set?
    if ~isempty(fcisets) % no causal effect, set
        decPag= 3;
    else  % causal effect, o set %
        decPag= 2;
    end
end
end