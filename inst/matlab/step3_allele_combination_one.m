function [col, combinations_1, n_comb_1] = step3_allele_combination_one (polyploid_alleles, ploidy_level)
D = size(polyploid_alleles);
logical_array = zeros(D(1),ploidy_level);

for i = 1:D(1)
   for j = 1:ploidy_level
       sel = 1-isempty(polyploid_alleles{i,j});
       logical_array(i,j) = sel;
   end 
end
logical_vector_sum = sum(logical_array,2);
logical_vector = zeros(length(logical_vector_sum),1);
for k = 1:length(logical_vector)
%     if logical_vector_sum(k) > ploidy_level/2 logical_vektor(k,1) = 1;
    if logical_vector_sum(k) > 1 logical_vektor(k,1) = 1;
    else logical_vektor(k,1) = 0;
    end
end
col = find(logical_vektor);
polyploid_alleles_sel = cell(length(col),ploidy_level);
for l = 1:length(col)
    for m = 1:ploidy_level
    polyploid_alleles_sel{l,m} = polyploid_alleles{col(l),m};
    end
end

emptyCells = cellfun(@isempty,polyploid_alleles_sel);
B = size(polyploid_alleles_sel);
polyploid_alleles_sel(emptyCells) = {'empty'};

j=1;
comb = zeros(ploidy_level/2,1);
fac = zeros(ploidy_level/2,1);
for i = 2:2:ploidy_level
    comb(j,1) = nchoosek(i, 2);
    fac(j) = j;
    j = j+1;
end
pr = prod(comb);
fac_pr = prod(fac);
n_comb_1 = (1/fac_pr)*pr;

v = 1:ploidy_level;
C = perms (v);
dC = C(:,2:2:end) - C(:,1:2:end);
ind = sum (sign (dC) - 1, 2) == 0;
C = C(ind,:);

for i = 1:2:(ploidy_level-2)
    dC = C(:,i+2) - C(:,i);
    ind = sum (sign (dC) - 1, 2) == 0;
    C = C(ind,:); 
end


combinations_1 = cell(n_comb_1*B(1),ploidy_level);
n = 1;
for i = 1:B(1)
    for k = 1:n_comb_1
    for j = 1:B(2)
       combinations_1(n,j) = polyploid_alleles_sel(i,C(k,j));
    end
    n = n+1;
    end
end


