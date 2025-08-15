function [S_MNW,std_MNWE]=score_MNHFE(MNHFE,alpha)
%%This fucntion calculate the score of a  mixed-normal-based hesitant fuzzy number (MNHFS),
% based on the paper with DOI: https://doi.org/10.1016/j.eswa.2023.121834

% Author: Dr. Nahia Mourad
% Affiliation: The British University in Dubai
% Date: Feb 4, 2025

if nargin==1
    alpha=0.5;
end

PHFE=MNHFE{1};
MNWE=MNHFE{2};

if size(MNWE,2)~=3
    disp("The mixed normal wiggly element is inapropriate, it should be triangular." + ...
        " Check the function construct_MNHFE")
    return
end    
n=length(PHFE);
if rem(n,2)==1
    disp("The probabilistic hesitant fuzzy number is inapropriate, the size should be even." + ...
        " Check the function construct_MNHFE")
    return
end

HFE=PHFE(1:2:end);
p=PHFE(2:2:end);
if logical(sum(p))==0 %%if the probability doesn't sum to 1
    disp("The sum of probability in the hesitant fuzzy number is not one." + ...
        " Check the function score_MNHFE")
    return
end

mean_PHFE=dot(HFE,p);
std_PHFE=sqrt(dot(p,(HFE-mean_PHFE).^2));

L=MNWE(:,1);
M=MNWE(:,2);
U=MNWE(:,3);
mean_MNWE=(L+M+U)/3;
std_MNWE=sqrt(L.^2+M.^2+U.^2-L.*M-L.*U-M.*U);
S_MNW=alpha*(mean_PHFE-std_PHFE)+(1-alpha)*(dot(mean_MNWE-std_MNWE,p));
end