% 自编SNK模拟：每轮排序，保留原标签与共同方差分母。
function [out, counts]=snk_case_mat(mu,Z,scale_q,crit_snk,qcrit,model_sigma,model_n)
    B=size(Z,1);
    X=Z*model_sigma/sqrt(model_n)+mu;
    rej=false(B,4,4);
    sf=false(B,1);
    tf=false(B,1);

    for b=1:B
        [~,o]=sort(X(b,:),'descend');
        for r=4:-1:2
            for i=1:(5-r)
                j=i+r-1;
                q=(X(b,o(i))-X(b,o(j)))/scale_q(b);
                gate=(i==1||rej(b,i-1,j))&&(j==4||rej(b,i,j+1));
                rr=gate&&(q>crit_snk(r));
                rej(b,i,j)=rr;
                null=mu(o(i))==mu(o(j));
                sf(b)=sf(b)||(rr&&null);
                tf(b)=tf(b)||(q>qcrit&&null);
            end
        end
    end
    counts=[sum(tf),sum(sf)];
    out=counts/B;

end
