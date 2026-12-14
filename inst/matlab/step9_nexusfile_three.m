function step9_nexusfile_three (optimal_allele_combinations, nex_file_3, unpruned_gene_trees, phylonet_command, diploid_alleles)

si = size(optimal_allele_combinations);
optimal_allele_combinations_2 = optimal_allele_combinations;
for i = 1:si(1)-1
    optimal_allele_combinations_2{i} = strcat(optimal_allele_combinations_2{i},';');
end

polyploid_alleles = horzcat(optimal_allele_combinations_2{:,1});
polyploid_alleles(polyploid_alleles==' ')=[];

s = size(unpruned_gene_trees);
gene_tree_cat = '(';
for i = 1:s
    gene_tree_cat = strcat(gene_tree_cat,'g',num2str(i),',');
end
gene_tree_cat = strcat(gene_tree_cat,')');
gene_tree_cat = regexprep(gene_tree_cat, ',)', ')');


fid_out = fopen (nex_file_3, 'wt');

fprintf (fid_out, '#NEXUS\n\nBEGIN TREES;\n\n');

for r = 1:s(1)
   line = unpruned_gene_trees{r,:};
   fprintf (fid_out, '%s%s%d%s%s\n','Tree ','g',r,' = ',line);
end
fprintf (fid_out, '\nEND;\n\n\nBEGIN PHYLONET;\n\n');

line = strcat(phylonet_command, gene_tree_cat,' -a <',diploid_alleles,';',polyploid_alleles,'>',';');
fprintf (fid_out, '%s\n',line); 


fprintf (fid_out, '\nEND;\n');
fclose (fid_out);