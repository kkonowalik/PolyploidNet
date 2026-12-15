function [allele_array_all]  = step5_analyze_outputfile_one (txt_file, phylonet_command, col, n_comb_1_sel, ploidy_level, polyploid_alleles, polyploid_species)

txt_fid = fopen (txt_file, 'rt');
txt_lines_in = textscan(txt_fid, '%s','delimiter','\n');
txt_lines_in = txt_lines_in{1};
fclose (txt_fid);

D = size(col);
select = cell (D(1),1);

TF = strcmp(phylonet_command,'Infer_ST_MDC');
if TF ==1
  
    for i = 1:D(1)
    number = n_comb_1_sel(i);
    lineages = zeros (number, 1);
        for j = 1:number
            line_nr =  sum(n_comb_1_sel(1:(i-1),1))*4 + j*4;
            line = txt_lines_in{line_nr};
            tokens = regexp (line, '.*lineages:(\d+)', 'tokens');
            lineages(j) = str2double (tokens{1});
        end
        [~, minind] = min (lineages);
    line_nr = sum(n_comb_1_sel(1:(i-1),1))*4 + 4 * minind - 2;
    line = txt_lines_in{line_nr};
    searchexp = strcat('(',polyploid_species,'_1',':.*>)');
    tokens = regexp (line ,searchexp, 'tokens');
    tokens = regexprep(tokens{1}, '>', '');

    select(i,1) = tokens;
    select_split = regexp(select,';','split');  
    end
    
else    
    for i = 1:D(1)
    number = n_comb_1_sel(i);
    lineages = zeros (number, 1);
        for j = 1:number
            line_nr =  sum(n_comb_1_sel(1:(i-1),1))*3 + j*3;
            line = txt_lines_in{line_nr};
            tokens = regexp (line, '.*; (\d+)', 'tokens');
            lineages(j) = str2double (tokens{1});
        end
        [~, minind] = min (lineages);
    line_nr = sum(n_comb_1_sel(1:(i-1),1))*3 + 3 * minind - 1;
    line = txt_lines_in{line_nr};
    searchexp = strcat('(',polyploid_species,'_1',':.*>)');
    tokens = regexp (line ,searchexp, 'tokens');
    tokens = regexprep(tokens{1}, '>', '');

    select(i,1) = tokens;
    select_split = regexp(select,';','split');  
    end
end
 
E = size(select_split);
allele_array = cell(E(1),ploidy_level/2);
for i = 1:E(1)
    sel = select_split{i};
    for j = 1:length(sel)
        token = regexprep(sel(j),'(.*:)','');
        allele_array(i,j)= token; 
    end
   
end

D = size(polyploid_alleles);
all = 1:D(1);
all = all';
Lia = ismember(all,col);
noncol = find(Lia==0);

a = isempty(noncol);
if a == 1
    allele_array_all = allele_array;
else
    for i = 1:length(noncol)
        allele_array_all = vertcat(allele_array,polyploid_alleles(noncol(i),1:ploidy_level/2));
        allele_array = allele_array_all;
    end
    
end 
