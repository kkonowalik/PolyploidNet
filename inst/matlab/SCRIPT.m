clear;
gene_tree_file = 'Data/example.txt'; % path to the input file and input file-name
phylonet_command = 'Infer_ST_MDC';% PhyloNet command: Infer_ST_MDC_Time includes branchlength, Infer_ST_MDC excludes branchlength
polyploid_species_all = {'T'}; % list of polyploid species; individual species in quotation marks and divided by commas
ploidy_level_all = [4]; % list of ploidy levels of polyploid species in the same sequences as above and separated by commas
outgroup = {'O'}; % single outgroup species in quotation marks
%%
optimal_allele_combinations = cell(length(polyploid_species_all),1);
for i = 1:length(polyploid_species_all) 
polyploid_species = polyploid_species_all(i);
polyploid_species = polyploid_species{1};
ploidy_level = ploidy_level_all(i);
%% step1: gene trees are imported from the input-file, pruned to keep only the ith polyploid species, and printed to a txt-file.
input_file = gene_tree_file;
output_file = strcat('Data/',polyploid_species,'_pruned','.txt');
polyploid_species_sel = polyploid_species_all;
polyploid_species_sel(i) = [];
species_pruned = polyploid_species_sel;
[unpruned_gene_trees] = step1_pruning_gene_trees(input_file, output_file, species_pruned);
%% step2: the alleles of the ith polyploid species are picked from the pruned gene trees for the following permutation step.
[polyploid_alleles, diploid_alleles ,all_gene_trees] = step2_polyploid_allele_picking (output_file, ploidy_level, polyploid_species);
%% step3: for each locus, all possible parental allele pairs for the ith polyploid species are built and stored.
[col, combinations_1, n_comb_1] = step3_allele_combination_one (polyploid_alleles, ploidy_level);
%% step4: a nexus file is created to run a MDC analysis for each of the combinations built in step 3 together with all diploid accessions and the underlying gene tree collection. This file is automatically passed to the program PhyloNet which produces a text file with the results of the analysis.
nex_file = strcat('Data/',polyploid_species,'_step',num2str(1),'.nex');
txt_file = strcat('Data/',polyploid_species,'_step',num2str(1),'.txt');
[n_comb_1_sel, polyploid_species_names] = step4_nexusfile_one (nex_file, col, all_gene_trees, n_comb_1, phylonet_command, diploid_alleles, polyploid_species,combinations_1, ploidy_level);
cmd = ['java -jar PhyloNet_3.5.0.jar ', nex_file, ' > ' , txt_file];
disp (cmd);
system(cmd);
%% step5: the results of the PhyloNet run of step 4 are analyzed locus-wise to find that combination of parental alleles in the polyploid, for which the lowest number of deep coalescences in the species tree inference procedure is found. 
[allele_array_all]  = step5_analyze_outputfile_one (txt_file, phylonet_command, col, n_comb_1_sel, ploidy_level, polyploid_alleles, polyploid_species);
%% step6: a matrix for all possible combinations of allele pairs across loci is built for the ith polyploid.
s = size(all_gene_trees);
n_genes = s(1);
masks = step6_allele_combination_two (ploidy_level, n_genes);
%% step7: a second nexus file is created to perform a MDC analysis for each of the possible combinations of allele pairs across loci (step6), considering the locus-wise allele pairs found in step5. This file is automatically passed to the program PhyloNet. 
nex_file_2 = strcat('Data/',polyploid_species,'_step',num2str(2),'.nex');
txt_file_2 = strcat('Data/',polyploid_species,'_step',num2str(2),'.txt');
step7_nexusfile_two (allele_array_all, masks, ploidy_level, polyploid_species, all_gene_trees, phylonet_command, diploid_alleles, nex_file_2)
cmd = ['java -jar PhyloNet_3.5.0.jar ', nex_file_2, ' > ' , txt_file_2];
disp (cmd);
system(cmd);
%% step8: the PhyloNet output of step7 is imported and that allele combination across loci (step6) with the minimal number of extra lineages is selected and stored.
[tokens]= step8_analyze_outputfile_two (masks, txt_file_2, phylonet_command, polyploid_species);
optimal_allele_combinations{i,1} = tokens{1};
end
%% step9: a final nexus-file is created including all polyploid species and the species-wise allele pair combinations (representing diploid parental genomes) found in step1-step8. This file is automatically passed to the program PhyloNet. 
nex_file_3 = strcat('Data/','final_run','_step',num2str(3),'.nex');
txt_file_3 = strcat('Data/','final_run','_step',num2str(3),'.txt');
step9_nexusfile_three (optimal_allele_combinations, nex_file_3, unpruned_gene_trees, phylonet_command, diploid_alleles)
cmd = ['java -jar PhyloNet_3.5.0.jar ', nex_file_3, ' > ' , txt_file_3];
disp (cmd);
system(cmd);
%% step10: the PhyloNet output of step9 is imported and the final tree is rerooted and displayed
[tree_rooted]= step10_analyze_outputfile_three (txt_file_3, phylonet_command, outgroup);
view(tree_rooted);
