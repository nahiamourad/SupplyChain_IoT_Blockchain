function [result,region,DM_agg]=TWD_v3(DM1,DM2,DM3,Benefit,Weight,sigma,Agg_name,Fuzzy,fuzzy_best,fuzzy_worst,divergence_name)
%% Author: Dr. Nahia Mourad, British University in Dubai, 
%  Updated: Feb 7, 2025
%% Inputs
% DM1,DM2,DM3:Three different opinion matrices
% Benefit: A binary vector with element 1 for benefit type criterion and 0 for cost-type
% criterion
% Weight: Weight vector
% sigma: the risk avoidance coefficient, sigma in [0,1]
% Agg_fun: The name of the aggregation operator to be used
% Fuzzy: cell of Fuzzy numbers
% fuzzy_best/worst: the best and worst fuzzy number
% divergence_name: the name including the parameter of the divergence to be used to calculate the
% distance between each fuzzy number and the best/worst fuzzy number. Check
% Chen dievergence for example.
%% Outputs
% result: A six-column matrix as shown below with probabilities on column 3 and ranks on column 4


%%%%%Size check
[m,n]=size(DM1);

if ~isequal(size(DM2),size(DM1),[m,n])
    disp('Decision MAtrices size should be same!')
    return
end
if iscolumn(Weight)
    Weight=Weight';
end
if iscolumn(Benefit)
    Benefit=Benefit';
end
if ~isequal(size(Benefit,2),size(Weight,2),n)
    disp('Weight size is not compatible with the TWD_v2 function!')
    return
end

%%%%%Fuzification of the three Decision Matrices
DM1_fuzzy=Fuzzification(DM1,Fuzzy);
DM2_fuzzy=Fuzzification(DM2,Fuzzy);
DM3_fuzzy=Fuzzification(DM3,Fuzzy);

Agg_fun=str2func(Agg_name);
%%%%Aggregating the fuzzy numbers
%%%%then Calculating Divergence
DM_agg=cell(m,n);
[div_pos,div_neg,div_neg_pos]=deal(zeros(m,n));
for i=1:m
    for j=1:n
        DM_agg{i,j}=Agg_fun({DM1_fuzzy{i,j};DM2_fuzzy{i,j};DM3_fuzzy{i,j}});
        if(Benefit(j)==1)
            fuzzy_pos=fuzzy_best;
            fuzzy_neg=fuzzy_worst;
        else
            fuzzy_pos=fuzzy_worst;
            fuzzy_neg=fuzzy_best;
        end
        divergence=str2func(divergence_name(1:end-2));
        divergence_parameter=str2double(divergence_name(end));
        div_pos(i,j)=divergence(DM_agg{i,j},fuzzy_pos,divergence_parameter);
        div_neg(i,j)=divergence(DM_agg{i,j},fuzzy_neg,divergence_parameter);
        div_neg_pos(i,j)=divergence(fuzzy_pos,fuzzy_neg,divergence_parameter);
    end
end

%%%Calculate Conditional Probability
S=(div_pos./div_neg_pos)*Weight';
S_min=min(S);
QQ=(S-S_min)./(max(S)-S_min);
pr=1-QQ;

%%%Calculate the thresholds alpha and beta
Q_max=div_pos*Weight';
Q_min=div_neg*Weight';
alpha=((1-sigma).*Q_max)./(((1-sigma).*Q_max)+(sigma.*Q_min));
beta=((sigma).*Q_max)./(((sigma).*Q_max)+((1-sigma).*Q_min));

alpha_av=mean(alpha);
beta_av=mean(beta);

%%%Regions
region=cell(m,1);
region(pr>=alpha_av)={'POS'};
region(and(pr>beta_av,pr<alpha_av))={'BND'};
region(pr<=beta_av)={'NEG'};


%%%Rank alternatives
rank=rankWithDuplicates(pr);
result=[S QQ pr rank' alpha beta];
end