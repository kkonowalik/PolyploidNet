function step7_nexusfile_two (allele_array_all, masks, ploidy_level, polyploid_species, all_gene_trees, phylonet_command, diploid_alleles, nex_file_2)

s = size(allele_array_all);
for i = 1:s(1)
    for j = 1:s(2)
        empty = isempty(allele_array_all{i,j});
        if empty == 1
            allele_array_all{i,j} = 'empty';
        end
    end
end
allele_array_all_conv = allele_array_all';

m1 = size(masks);
m2 = size(masks{1});
combinations2 = cell(m2(1),ploidy_level/2);

for i = 1:m1(1)
mask = masks{i};
combinations2_prep = cell(m2(1),m2(2)+1);
    for j = 1:m2(1)
    combinations2_prep{j} = strcat(polyploid_species,'_',num2str(i),':');
    end
    for k = 1:m2(1)
        for l = 1:m2(2)
            combinations2_prep{k,l+1} = strcat(allele_array_all_conv{mask(k,l),l},',');
        end
    end
    for m = 1:m2(1)
        for n = 1:m2(2)+1
            TF = strcmp(combinations2_prep{m,n},'empty,');
            if TF == 1
            combinations2_prep{m,n} = [];
            end
        end
    end
    for o = 1:m2(1)
        combinations2{o,i} = horzcat(combinations2_prep{o,:});
    end
end
for p = 1:m2(1)
    for q = 1:ploidy_level/2
        str = strcat(combinations2(p,q),';');
        str = regexprep(str, ',;', ';');
        combinations2(p,q) = str;
    end
end


s = size(all_gene_trees);

gene_tree_cat = '(';
for i = 1:s
    gene_tree_cat = strcat(gene_tree_cat,'g',num2str(i),',');
end
gene_tree_cat = strcat(gene_tree_cat,')');
gene_tree_cat = regexprep(gene_tree_cat, ',)', ')');

fid_out = fopen (nex_file_2, 'wt');

fprintf (fid_out, '#NEXUS\n\nBEGIN TREES;\n\n');

for r = 1:s(1)
   line = all_gene_trees(r,:);
   fprintf (fid_out, '%s%s%d%s%s\n','Tree ','g',r,' = ',line);
end
fprintf (fid_out, '\nEND;\n\n\nBEGIN PHYLONET;\n\n');

for t = 1:length(combinations2)
horzcat(combinations2{t,:});
line = strcat(phylonet_command, gene_tree_cat,' -a <',diploid_alleles,';',horzcat(combinations2{t,:}),'>',';');
line = regexprep(line, ';>', '>');
fprintf (fid_out, '%s\n',line); 
 end

fprintf (fid_out, '\nEND;\n');
fclose (fid_out);