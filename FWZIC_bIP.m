function[weight,EDM_fuzzy,EDM_agg,Scores]=FWZIC_bIP(EDM,FNs,agg_function,score_function,min_score,expert_weight)
%%%Input: EDM: Expert Decision Matrix.
%%%       FNs: Array of cells containing fuzzy numbers in order.
%%%       agg_function: Name of the aggregation function to be used
%%%       score_function: Name of the score function to be used
%%%       min_score: Is the lower bound of the score function
%%%       expert_weight: Is the weight given to the experts
%%%Output: Weights based on FWZIC and SWARA
[s,n]=size(EDM);
EDM_fuzzy=Fuzzification(EDM,FNs);

EDM_agg=cell(1,n);
Scores=zeros(1,n);
agg_fun=str2func(agg_function);
score_fun=str2func(score_function);
%If their is no preferance among experts then the experts weights are
%equally distributed
if nargin==5
    expert_weight=ones(s,1)/s;
end

for j=1:n
    EDM_agg{j}=agg_fun(EDM_fuzzy(:,j),expert_weight);
    Scores(j)=score_fun(EDM_agg{j});
end

if(Scores(Scores<0))
    results=SWARA(Scores-min_score);
else
    results=SWARA(Scores);
end

weight=results(end,:);

    if any(weight<0)
        disp('Obtained Negative weights check the minimum score input to the FWZIC_bIP function')
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%% The function SWARA will involve the inter-relation ship among the
%%%%%% criteria
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [results]=SWARA(S)
eps=10^-8;
m=max(size(S));
[a,Ind]=sort(S,'descend');
[sig,k,omega]=deal(zeros(1,m));
for i=1:m
    if i==1
        sig(i)=1;
        k(i)=1;
        omega(i)=1;
    else
        sig(i)=a(i)/a(i-1);
        if (abs(sig(i)-1)<eps)
            sig(i)=0;
        end
        k(i)=sig(i)+1;
        omega(i)=omega(i-1)/k(i);
    end
end
w=omega./sum(omega);
sig(Ind)=sig;
k(Ind)=k;
omega(Ind)=omega;
w(Ind)=w;
results=[S;sig;k;omega;w];
end