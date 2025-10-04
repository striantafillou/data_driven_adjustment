function printsets(setsbin);
    fprintf('Sets ');
for i=1:size(setsbin,1)
    fprintf('\t [%s]', num2str(find(setsbin(i, :))));
end
fprintf('\n')
end