function masks = step6_allele_combination_two (ploidy_level, n_genes)

n = n_genes;
p = ploidy_level / 2;

perm = perms (p:-1:1)';
x = 1;
for i=1:n-1
   x = insert (x, size(perm,2)); 
end
mask = perm(:,x(:));
masks = cell(p,1);
for i=1:p
    masks{i} = reshape (mask(i,:), [], n);
end

function y = insert (x, np)

m = size (x,1);

xx = repmat (x, np, 1);
pp = repmat (1:np, m, 1);

y = [xx pp(:)];


