function d_MNW=dist_MNHFE(MNHFE1,MNHFE2,lambda)
%%This fucntion calculate the generalized normalized distance between two  
% mixed-normal-based hesitant fuzzy numbers (MNHFS),
% based on the paper with DOI: https://doi.org/10.1016/j.eswa.2023.121834

% Author: Dr. Nahia Mourad
% Affiliation: The British University in Dubai
% Date: Feb 5, 2025

if nargin==2
    lambda=2;
end
alpha=0.5;

PHFE1=MNHFE1{1};
MNWE1=MNHFE1{2};
HFE1=PHFE1(1:2:end);
p1=PHFE1(2:2:end);
n1=length(PHFE1);

PHFE2=MNHFE2{1};
MNWE2=MNHFE2{2};
HFE2=PHFE2(1:2:end);
p2=PHFE2(2:2:end);
n2=length(PHFE2);

if size(MNWE1,2)~=3||size(MNWE2,2)~=3
    disp("The mixed normal wiggly element is inapropriate, it should be triangular." + ...
        " Check the function dist_MNHFE")
    return
end    

if rem(n1,2)==1||rem(n2,2)==1
    disp("The probabilistic hesitant fuzzy number is inapropriate, the size should be even." + ...
        " Check the function dist_MNHFE")
    return
end

if logical(sum(p1))==0||logical(sum(p2))==0
    disp("The sum of probability in the hesitant fuzzy number is not one." + ...
        " Check the function dist_MNHFE")
    return
end

%%rank the MDs in the HFEs in ascending order
[HFE1,idx]=sort(HFE1,'ascend');
p1=p1(idx);
MNWE1=MNWE1(idx,:);

[HFE2,idx]=sort(HFE2,'ascend');
p2=p2(idx);
MNWE2=MNWE2(idx,:);

n1=n1/2;
n2=n2/2;

%%pretreatment for the MNHFE to get the same length
if(n1~=n2)
    if n1<n2
        [HFE1,p1,MNWE1]=dist_pretreatment(n1,HFE1,p1,n2);
        n1=n2;
    else
        [HFE2,p2,MNWE2]=dist_pretreatment(n2,HFE2,p2,n1);
    end
end

%%Pull the lower middle and upper componenet in the triangular fuzzy number
L1=MNWE1(:,1)';
M1=MNWE1(:,2)';
U1=MNWE1(:,3)';

L2=MNWE2(:,1)';
M2=MNWE2(:,2)';
U2=MNWE2(:,3)';

d_MNW=nthroot(alpha/n1*sum(abs(HFE1.*p1-HFE2.*p2).^lambda)...
    +(1-alpha)/n1*sum(abs(L1.*p1-L2.*p2).^lambda...
    +abs(M1.*p1-M2.*p2).^lambda+abs(U1.*p1-U2.*p2).^lambda)/3,lambda);
end

function [HFE,p,MNWE]=dist_pretreatment(n,HFE,p,nbig)
HFE(n:nbig)=HFE(n);
p(n:nbig)=p(n)/(nbig-n+1);
PHFE(1:2:2*nbig-1)=HFE;
PHFE(2:2:2*nbig)=p;
MNHFE=construct_MNHFE(PHFE);
MNWE=MNHFE{2};
end