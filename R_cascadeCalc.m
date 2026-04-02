function [R_cascade] = R_cascadeCalc(H_cascade, HMean_cascade, N_AP, Ngroup, L, S, nbrOfRealizations, K)

R_cascade = zeros(N_AP, N_AP, L, K, S, Ngroup);

for t = 1:nbrOfRealizations
    for s = 1:S
        for k = 1:K
            for l = 1:L
                for j = 1:Ngroup
                    R_cascade(:,:,l,k,s,j) = R_cascade(:,:,l,k,s,j) + (H_cascade((l-1)*N_AP+1 : l*N_AP,(s-1)*Ngroup+j,t,k) - HMean_cascade((l-1)*N_AP+1 : l*N_AP,(s-1)*Ngroup+j,t,k))*(H_cascade((l-1)*N_AP+1 : l*N_AP,(s-1)*Ngroup+j,t,k) - HMean_cascade((l-1)*N_AP+1 : l*N_AP,(s-1)*Ngroup+j,t,k))';
                end
            end
        end
    end

end

R_cascade = R_cascade/nbrOfRealizations;