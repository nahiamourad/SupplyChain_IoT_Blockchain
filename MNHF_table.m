function T=MNHF_table(MN)
[m,n]=size(MN);
T=table();
rows=[];
[c_h,c_NW]=deal(cell(m,n));

for j=1:n
    for i=1:m
        [m1,n1]=size(MN{i,j}{1});
        [~,n2]=size(MN{i,j}{2});
        if m1~=1
            disp('The first cell should contain pHFE and should be a vector')
            return
        end

        if n2~=3
            disp('The second cell should contain Triangular elements')
            return
        end
        n_h=n1/2;
        c_h{i,j}=reshape(MN{i,j}{1},2,n_h)';
        c_NW{i,j}=MN{i,j}{2};
        
        if j==1
         rows=[rows; repmat(strcat("XX_",num2str(i)),n_h,1)];
        end
    end
    var_name=strcat(["$\gamma_i$" ,"$p_i$"],'-$F$',num2str(j));
    T_h=array2table(cell2mat(c_h(:,j)),'VariableNames',var_name);
    var_name=strcat(["$\tilde{\theta}_i^L$" ,"$\tilde{\theta}_i^M$" ,"$\tilde{\theta}_i^U"],'-$F$',num2str(j));
    T_NW=array2table(cell2mat(c_NW(:,j)),"VariableNames",var_name);
    if j==1
        T=array2table(rows);
    end
    T=[T T_h T_NW];
end
end