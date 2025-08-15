function MNHFE=construct_MNHFE(PHFE)
%%This fucntion transform probabilistic hesitant fuzzy element into mixed-normal-based
% hesitant fuzzy element (MNHFE), based on the paper with DOI: https://doi.org/10.1016/j.eswa.2023.121834

% Author: Dr. Nahia Mourad
% Affiliation: The British University in Dubai
% Date: Feb 4, 2025

n=length(PHFE);
if rem(n,2)==1
    disp("The probabilistic hesitant fuzzy number is inapropriate, the size should be even." + ...
        " Check the function construct_MNHFE")
    return
end
n=n/2;

epsilon=1e-6;
HFE=PHFE(1:2:end);
p=PHFE(2:2:end);
if abs(sum(p)-1)>epsilon %%if the probability doesn't sum to 1
    disp(sum(p))
    disp("The sum of probability in the hesitant fuzzy number is not one." + ...
        " Check the function construct_MNHFE")
    return
end

mean_PHFE=dot(HFE,p);
std_PHFE=sqrt(dot(p,(HFE-mean_PHFE).^2));


%%%Wiggly Range
f_tilde=wiggly_fun(HFE,n,std_PHFE,p,HFE);
range(:,1)=HFE-f_tilde;
range(:,2)=HFE+f_tilde;

%%%Real preference degree
if(mean_PHFE~=0.5)
    normalized_HFE=HFE./sum(HFE);
    vec=1:n;
    vec=(n-vec)/(n-1);
    rpd=dot(normalized_HFE,vec);
    if(mean_PHFE>0.5)
        rpd=1-rpd;
    end
elseif(mean_PHFE==0.5)
    rpd=0.5;
end

%%%Normal wiggly Element
NWE(:,1)=max(range(:,1),0);
NWE(:,2)=(2*rpd-1)*f_tilde+HFE;
NWE(:,3)=min(range(:,2),1);

%%%Check the TFE
idx=find(NWE(:,2)>NWE(:,3));
if ~isempty(idx)
    NWE(idx,2)=NWE(idx,3);
end

idx=find(NWE(:,2)<NWE(:,1));
if ~isempty(idx)
    NWE(idx,2)=NWE(idx,1);
end

%%% Condition check
if max(NWE,[],'all')>1 || min(NWE,[],'all')<0
    disp('The constructed MNWE is incorrect, check the function construct_MNHFE');
    return
end
%%%Normal Wiggly Hesitant Fuzzy Element
MNHFE={PHFE,NWE};
end


function f=wiggly_fun(t,n,std_PHFE,p,HFE)
f=zeros(size(t));
for j=1:n
    f=f+p(j)*exp(-((t-HFE(j)).^2)/(2*std_PHFE^2));
end
f=f*std_PHFE;
end