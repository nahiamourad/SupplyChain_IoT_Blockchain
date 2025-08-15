function Agg=agg_MNHFE(MNHFEs,w)
%%This fucntion aggregate a column array of cells containing  mixed-normal-based
% hesitant fuzzy elemnts (MNHEs),based on the paper with DOI: to be
% published.

% Author: Dr. Nahia Mourad
% Affiliation: The British University in Dubai
% Date: Feb 5, 2025 Updated Jul 24, 2025

n=length(MNHFEs);
if nargin==1
    w=ones(1,n)/n;
end

if(size(w)~=n)
    disp('Incorrect Aggregartion. Check agg_MNHFE function');
    return
end

[h,p,s_h,phi]=deal(cell(1,n));
for i=1:n
    MNHFE=MNHFEs{i};
    PHFE=MNHFE{1};
    h{i}=PHFE(1:2:end);
    p{i}=PHFE(2:2:end);
    epsilon=1e-6;
    if (sum(p{i})-1)>epsilon
        disp("The sum of probability in the hesitant fuzzy number is not one." + ...
            " Check the function agg_MNHFE")
        return
    end
    s_h{i}=1:max(size(h{i}));
    phi{i}=MNHFE{2};
end

possible=cartprod(s_h{1:n});
k=size(possible,1);
[Agg_h,Agg_p]=deal(ones(1,k));
Agg_psi=ones(k,3);
for j=1:k
    for i=1:n
        Agg_h(j)=Agg_h(j)*(1-h{i}(possible(j,i)))^w(i);
        Agg_p(j)=Agg_p(j)*p{i}(possible(j,i));
        for LMU=1:3
            Agg_psi(j,LMU)=Agg_psi(j,LMU)*(1-phi{i}(possible(j,i),LMU))^w(i);
        end
    end
end

if abs(sum(Agg_p)-1)>epsilon
    sum(Agg_p)
    disp(['Their is a problem in the aggregated MNHFE. The probability didnt sum to one; ' ...
        'Check the function agg_MNHFE'])
    return
end

Agg_ph=reshape([1-Agg_h;Agg_p],1,2*k);
Agg_psi=1-Agg_psi;
Agg={Agg_ph,Agg_psi};
end