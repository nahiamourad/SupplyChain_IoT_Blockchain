clear
clc

file_name='Results_supply.xlsx';
DecMaker=["SCL" "BC"  "IoTST"];
LLM=["DeepSeek" "Gimini" "ChatGPT" "Qwen"];
Aspects=["$F_1$" "$F_2$" "$F_3$" "$F_4$" "$F_5$"];
Alternatives=readcell(file_name,'Sheet','Data','Range','B3:B42');
divergences={'dist_MNHFE_1','dist_MNHFE_2'};

draw=1;     %%draw is a parameter indicating whether to draw TWD results or no
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%Fuzzy: mixed-normal-based hesitant fuzzy set (MNHFS)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%Define the probabilistic hesitant fuzzy elements (PFFEs). Note that 5 means best and 1 means worst
% Linguistic conversion scale with corresponding PHFEs from https://doi.org/10.1038/s41598-023-37200-2
PHFEs{5}=[0.8,0.3	1.0,0.7];
PHFEs{4}=[0.7,0.5	0.8,0.5];
PHFEs{3}=[0.5,0.6	0.7,0.4];
PHFEs{2}=[0.3,0.3	0.5,0.7];
PHFEs{1}=[0.1,0.2	0.3,0.8];

PHFE_best= [0.9,0.2    1.0,0.8];
PHFE_worst=[0.0,0.8    0.1,0.2];

%%Build the mixed-normal-based hesitant fuzzy element MNHFS
MNHFEs=cell(1,5);
for i=1:5
    MNHFEs{i}=construct_MNHFE(PHFEs{i});
end

fuzzy_best=construct_MNHFE(PHFE_best);
fuzzy_worst=construct_MNHFE(PHFE_worst);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%% Weight by FWZIC based Interelationship Process
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
ImpMat_DeepSeek=readmatrix(file_name,'Sheet','Data','Range','L3:N7');
ImpMat_Gimini=readmatrix(file_name,'Sheet','Data','Range','L12:N16');
ImpMat_ChatGPt=readmatrix(file_name,'Sheet','Data','Range','L21:N25');
ImpMat_Qwen=readmatrix(file_name,'Sheet','Data','Range','L31:N35');



n_sce=length(DecMaker);
[EDM_fuzzy,EDM_agg,weight]=deal(cell(1,n_sce));
for s=1:n_sce
    ImpMat=[ImpMat_DeepSeek(:,s),ImpMat_Gimini(:,s),...
        ImpMat_ChatGPt(:,s),ImpMat_Qwen(:,s)];

    %%Use HQP to compute LLMs' weights
    [~,~,lambda, consensusIndex,trustLevel,~] = EnsembleRanking(ImpMat);

    %%Weights by FWZICbIP %the matrix is transposed
    [weight{s},EDM_fuzzy{s},EDM_agg{s},Scores]=FWZIC_bIP(ImpMat',MNHFEs,'agg_MNHFE','score_MNHFE',0,lambda);

    sheet_name=strcat('FWZIC_',DecMaker(s));
    writematrix([["LLM";LLM';"Scores";"Aspects Weights"],[Aspects;[ImpMat';Scores;weight{s}]]],file_name,'Sheet',sheet_name,'Range','A3');
    writematrix([["LLM";LLM';"ConsensusIndex";"TrustLevel"],["LLMs Weights";[lambda';consensusIndex;trustLevel]]],file_name,'Sheet',sheet_name,'Range','I3');

    T=MNHF_table(EDM_fuzzy{s});
    writetable(T,file_name,'Sheet',sheet_name,'Range','A12','WriteVariableNames',true)


    T=MNHF_table(EDM_agg{s});
    writetable(T,file_name,'Sheet',sheet_name,'Range','A23','WriteVariableNames',true)
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%Decision Matrix and opinion matrices
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% generate_opinion_matrix(file_name,'DM','C4:G43','DM','K4:O43');
% generate_opinion_matrix(file_name,'DM','C4:G43','DM','S4:W43');
% generate_opinion_matrix(file_name,'DM','C4:G43','DM','AA4:AE43');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
DM=readmatrix(file_name,'Sheet','DM','Range','C4:G43');
Opinion1=readmatrix(file_name,'Sheet','DM','Range','K4:O43');
Opinion2=readmatrix(file_name,'Sheet','DM','Range','S4:W43');
Opinion3=readmatrix(file_name,'Sheet','DM','Range','AA4:AE43');

%Dynamic localization
Benefit=ones(1,5); %All the criteria are of benefit type
Opinion1=localization(Opinion1,5,Benefit);
Opinion2=localization(Opinion2,5,Benefit);
Opinion3=localization(Opinion3,5,Benefit);

writematrix(Opinion1,file_name,'Sheet','DM','Range','K50');
writematrix(Opinion2,file_name,'Sheet','DM','Range','S50');
writematrix(Opinion3,file_name,'Sheet','DM','Range','AA50');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%% Three way decision
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
n_div=length(divergences);
sigma=0:0.05:0.45; %risk avoidance coefficient
n_sigma=length(sigma);
n_Alt=length(Alternatives);


results=cell(n_Alt,n_sigma*3+2);
[prob,rank]=deal(cell(1,n_sce));
[alpha,beta,regions]=deal(cell(n_sigma,n_sce));
[Ens_prob]=deal(cell(1,n_div));
[Ens_alpha,Ens_beta]=deal(cell(n_sigma,n_div));
for j=1:n_div
    divergence_name=divergences{j};
    for s=1:n_sce
        for i=1:n_sigma
            [result,region,DM_circular]=TWD_v3(Opinion1,Opinion2,Opinion3,Benefit,weight{s},sigma(i),'agg_MNHFE',MNHFEs,fuzzy_best,fuzzy_worst,divergence_name);
            if i==1
                prob{s}=result(:,3);
                rank{s}=result(:,4);
                results(:,1:2)=[num2cell(prob{s}),num2cell(rank{s})];
            end
            alpha{i,s}=result(:,end-1);
            beta{i,s}=result(:,end);
            regions{i,s}=region;
            results(:,2+3*(i-1)+1:2+3*(i-1)+3)=[num2cell(alpha{i,s}),num2cell(beta{i,s}),regions{i,s}];
        end

        sheet_name=['TWD_',char(DecMaker(s)),'_div',num2str(j)];
        TWD_Write_Draw(sheet_name,file_name,sigma,n_sigma,Alternatives,results,draw)
    end
    %%Ensemble over different experts
    [Ens_results,Ens_lambda,Ens_conTr(1,1),Ens_conTr(1,2),~]=Ensemble_TWD(prob,alpha,beta,n_Alt,n_sigma);
    Ens_prob{j}=cell2mat(Ens_results(:,1));
    Ens_alpha(:,j)=num2cell(cell2mat(Ens_results(:,3:3:end)),[1,n_sigma])';
    Ens_beta(:,j)=num2cell(cell2mat(Ens_results(:,4:3:end)),[1,n_sigma])';
    sheet_name=strcat('Ensemble_TWD_','div',num2str(j));
    TWD_Write_Draw(sheet_name,file_name,sigma,n_sigma,Alternatives,Ens_results,draw,Ens_lambda,Ens_conTr,n_Alt);
end


[Ens_results,Ens_lambda,Ens_conTr(1,1),Ens_conTr(1,2),~]=Ensemble_TWD(Ens_prob,Ens_alpha,Ens_beta,n_Alt,n_sigma);
sheet_name='Ensemble_TWD';
TWD_Write_Draw(sheet_name,file_name,sigma,n_sigma,Alternatives,Ens_results,draw,Ens_lambda,Ens_conTr,n_Alt);

close all


function TWD_Write_Draw(sheet_name,file_name,sigma,n_sigma,Alternatives,results,draw,Ens_lambda,Ens_conTr,n_Alt)

TWD_label=["Probability","Rank",reshape([strcat(repmat("alpha_sigma=",n_sigma,1),num2str(sigma')),...
    strcat(repmat("beta_sigma=",n_sigma,1),num2str(sigma')),...
    strcat(repmat("regions_sigma=",n_sigma,1),num2str(sigma'))]',1,[])];

writematrix(["Alternatives";Alternatives],file_name,'Sheet',sheet_name,'Range','A2');
writematrix(TWD_label,file_name,'Sheet',sheet_name,'Range','B2');
writecell(results,file_name,'Sheet',sheet_name,'Range','B3');
if draw==1
    figure('Name',sheet_name);
    TWD_graphing_v3(results(:,2),results(:,5:3:end),sigma,Alternatives)
    saveas(gcf,[sheet_name, '.png'],'png')
    %saveas(gcf,[sheet_name, '.tif'],'tiffn')
    close
end
if nargin> 7 %%If Ensemble results
    writematrix(["ConsensusIndex","TrustLevel";Ens_conTr],file_name,'Sheet',sheet_name,'Range',['B',num2str(n_Alt+7)]);
    writematrix(["Ensemble weights",Ens_lambda],file_name,'Sheet',sheet_name,'Range',['B',num2str(n_Alt+10)]);
end
end