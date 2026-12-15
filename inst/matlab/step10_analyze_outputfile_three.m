function [tree_rooted]= step10_analyze_outputfile_three (txt_file_3, phylonet_command, outgroup)
txt_fid = fopen (txt_file_3, 'rt');
txt_lines_in = textscan(txt_fid, '%s','delimiter','\n');
txt_lines_in = txt_lines_in{1};
fclose (txt_fid);

TF = strcmp(phylonet_command,'Infer_ST_MDC');

if TF ==1
        line = txt_lines_in{3};
 
else
        line = txt_lines_in{3};
        line = regexprep(line, '; .* total', ';');
end
line = regexprep(line, ':\d+', '')

tree = phytreeread(line);
sel = getbyname(tree, outgroup{1});
tree_rooted = reroot(tree,sel);

result = getnewickstr(tree_rooted,'DISTANCES',false);
tree_rooted = phytreeread(result);