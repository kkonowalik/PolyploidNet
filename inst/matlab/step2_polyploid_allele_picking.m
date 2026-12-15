function [polyploid_alleles, diploid_alleles ,all_gene_trees] = step2_polyploid_allele_picking (output_file,ploidy_level, polyploid_species)


trees_fid = fopen (output_file, 'rt');
trees_lines_in = textscan (trees_fid, '%s\n','delimiter','n');
trees_lines_in = trees_lines_in{1};
fclose (trees_fid);
diploid_alleles = trees_lines_in{length(trees_lines_in)};
all_gene_trees = char(trees_lines_in(1:(length(trees_lines_in)-1),:));
polyploid_alleles = cell(length(trees_lines_in)-1,ploidy_level);
for j = 1:(length(trees_lines_in)-1)
genetree = phytreeread(all_gene_trees(j,:));
leave_names = get(genetree,'LeafNames');
sel = getbyname(genetree, polyploid_species);
row = find(sel);
for i = 1:length(row)
polyploid_alleles{j,i} = char(leave_names{row(i)});
end
end
