function [n_comb_1_sel, polyploid_species_names] = step4_nexusfile_one (nex_file, col, all_gene_trees, n_comb_1, phylonet_command, diploid_alleles, polyploid_species,combinations_1, ploidy_level)

D = size(combinations_1);


col_gene_trees = cell(length(col),1);
for i = 1:length(col)
    col_gene_trees{i,1} = all_gene_trees(col(i),:);
    
end

gene_tree_names = cell(D(1),1);
k = 1;
for i = 1:length(col_gene_trees)
    for j = 1:n_comb_1
        gene_tree_names{k,1}= strcat('(','g', num2str(col(i)),')');
    k = k+1;
    end  
end


combinations_1_cat = cell(D(1),D(2)/2);
for i = 1:D(1)
    n = 1;
    for j = 1:2:D(2)
     sel = strcat(combinations_1(i,j),',',combinations_1(i,j+1));  
     sel = regexprep(sel, ',empty',{''} ); 
     sel = regexprep(sel, 'empty,',{''}); 
     sel = regexprep(sel, 'empty',{''}); 
     combinations_1_cat(i,n) = sel(1);
     n = n+1;    
    end
end

logical_array = zeros(D(1),D(2)/2);
for i = 1:D(1)
    for j = 1:D(2)/2
        TF = length(combinations_1_cat{i,j});
        if  TF == 0
            logical_array(i,j) = 0;
        else
            logical_array(i,j) = 1;
        end
    end
end

polyploid_species_names = cell(D(1),D(2)/2);
for i = 1:D(1)
    for j = 1:D(2)/2
        if logical_array(i,j) == 1
        polyploid_species_names{i,j} = strcat(polyploid_species,'_',num2str(j),':');
        else polyploid_species_names{i,j} = '';
        end
    end
end

allele_mapping = cell(D(1),D(2)/2);
for i = 1:D(1)
    for j = 1:D(2)/2
        line = strcat(polyploid_species_names(i,j),combinations_1_cat(i,j));
        allele_mapping{i,j} = line;
    end
end

S = size(allele_mapping);
allele_mapping_2 = cell(S(1),S(2)+(S(2)-1));

for i = 1:S(1)
    k = 1;
    for j = 1:2:S(2)+(S(2)-1)
        allele_mapping_2{i,j} = allele_mapping{i,k};
        k = k+1;
    end
end

S = size(allele_mapping_2);
for i = 1:S(1)
    for j = 1:S(2)
TF = isempty(allele_mapping_2{i,j});
if TF == 1 
    allele_mapping_2{i,j} = ';';
end
    end
end
fid_out = fopen (nex_file, 'wt');

fprintf (fid_out, '#NEXUS\n\nBEGIN TREES;\n\n');
for i = 1:length(col_gene_trees)
   line = col_gene_trees{i};
   fprintf (fid_out, '%s%s%d%s%s\n','Tree ','g',col(i),' = ',line);
end
fprintf (fid_out, '\nEND;\n\n\nBEGIN PHYLONET;\n\n');
n_comb_1_sel = zeros(length(col_gene_trees),1);
for j = 1:length(col_gene_trees)
    line_array = cell(n_comb_1,1);
 for i = 1:n_comb_1
        sel = strcat(allele_mapping_2{i+(j-1)*n_comb_1,:});
        line = strcat(phylonet_command, gene_tree_names{i+(j-1)*n_comb_1},' -a <',diploid_alleles,';',sel{1},'>',';');
        line = regexprep(line, ';>', '>');
        line = regexprep(line, ';>', '>');
        line = regexprep(line, ';>', '>');
        line = regexprep(line, ';>', '>');
     line_array{i,1} = line;  
 end
 unique_line_array = unique(line_array);
 n_comb_1_sel(j,1) = length(unique_line_array);
 for k = 1:length(unique_line_array)
     line = unique_line_array(k);
 fprintf (fid_out, '%s\n',line{1}); 
 end
end
fprintf (fid_out, '\nEND;\n');
fclose (fid_out);

