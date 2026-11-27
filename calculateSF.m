function SF = calculateSF(u, alpha, beta, D, K, OER_a, OER_b)
%INFO: evaluate the surviving fraction including OERs

%%INPUT:
%  u: [vector] oxygenation at each node (mmHg)
%  alpha: [+real] alpha parameter LQ
%  beta: [+real] beta parameter LQ
%  D: [+real] dose 
%  K, OER_a, OER_b: [+real] standard parameters for the caluclation of OERs 

%%OUTPUT:
%  SF: [vector] surviving fraction at each node

    [OER_a, OER_b]= getOERs(u, K, OER_a, OER_b);
    SF = exp((-(alpha./OER_a).*D - (beta./((OER_b).^2)).*(D.^2)));

end


function [OER_a, OER_b] = getOERs(u, K, OER_ma, OER_mb)
%Oxygen Enhacement Ratio Sovik et al. (2006)

    OER_a = OER_ma.*(u+K)./((u.*OER_ma)+K);
    OER_b = OER_mb.*(u+K)./((u.*OER_mb)+K);

end