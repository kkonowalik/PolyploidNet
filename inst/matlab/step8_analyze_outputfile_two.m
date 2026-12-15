function [tokens]= analysis_step7 (masks, txt_file_2, phylonet_command, polyploid_species)
txt_fid = fopen (txt_file_2, 'rt');
txt_lines_in = textscan(txt_fid, '%s','delimiter','\n');
txt_lines_in = txt_lines_in{1};
fclose (txt_fid);
s = size(masks{1});
lineages = zeros (s(1), 1);
TF = strcmp(phylonet_command,'Infer_ST_MDC');

if TF ==1
    
    for j = 1:s(1)
        line_nr = 4 * j;
        line = txt_lines_in{line_nr};
        tokens = regexp (line, '.*lineages:(\d+)', 'tokens');
        lineages(j) = str2double (tokens{1});
    end
    [~, minind] = min (lineages);
    line_nr = 4 * minind - 2;
    sel = txt_lines_in{line_nr};
    
 
else
    
    for j = 1:s(1)
        line_nr = 3 * j;
        line = txt_lines_in{line_nr};
        tokens = regexp (line, '.*; (\d+) extra lineages in total', 'tokens');
        lineages(j) = str2double (tokens{1});
    end
    [~, minind] = min (lineages);
    line_nr = 3 * minind -1 ;
    sel = txt_lines_in{line_nr};    
end

searchexp = strcat('(',polyploid_species,'_1',':.*)>');
    tokens = regexp (sel ,searchexp, 'tokens');
    tokens = tokens{1};
% Tree = phytreeread(tree);