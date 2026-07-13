function L = makeLegend(name,values)

L = cell(length(values),1);

for k = 1:length(values)

    L{k} = sprintf('%s = %.2f',name,values(k));

end

end