function [unpruned_gene_trees] = Pruning_tool(input_file, output_file, species_pruned)
trees_fid = fopen (input_file, 'rt');
trees_lines_in = textscan (trees_fid, '%s\n','delimiter','n');
trees_lines_in = trees_lines_in{1};
fclose (trees_fid);
pruned_trees = {length(trees_lines_in)};
unpruned_gene_trees = cell(length(trees_lines_in)-1,1);
for i = 1:length(trees_lines_in)-1
unpruned_tree = phytreeread(trees_lines_in{i});
unpruned_gene_trees{i,1} = trees_lines_in{i,1};
%view(unpruned_tree)
ind = getbyname(unpruned_tree,species_pruned);
sel = any(ind,2);
pruned_tree = prune(unpruned_tree,sel);
%view(pruned_tree)
format long
%newick = getnewickstr(pruned_tree,'DISTANCES',false);
newick = getnewickstr(pruned_tree,'DISTANCES',true);
pruned_trees{i} = newick;
end
fid_txt = fopen (output_file, 'wt');
for i = 1:length(pruned_trees)
line = pruned_trees{i};
fprintf (fid_txt, '%s\n', line);
end
fprintf (fid_txt, '%s\n', trees_lines_in{length(trees_lines_in)});
fclose (fid_txt);
