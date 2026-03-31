function [R_eq, H_eq, HMean_eq] = R_eqCalc(thetaMatrix, H_AP_RIS, H_RIS_UE, HMean_AP_RIS, HMean_RIS_UE, H_AP_UE, HMean_AP_UE, N_AP, L, K, nbrOfRealizations)
% Canal agregado con las fases de las RISs configuradas
HMean_eq_aux = zeros(L*N_AP,K, nbrOfRealizations);
H_eq_aux = zeros(L*N_AP, K, nbrOfRealizations);
h_reflected = zeros(L*N_AP,K,nbrOfRealizations);
h_mean_reflected = zeros(L*N_AP,K,nbrOfRealizations);
R_eq = zeros(N_AP, N_AP, L, K);
for t = 1:nbrOfRealizations
    theta_aux = thetaMatrix(:,:,t);
    h_reflected(:,:,t) =  H_AP_RIS(:,:,t) * diag(theta_aux(:)) * squeeze(H_RIS_UE(:, t, :));  % dim: (1x L*N_AP)
    h_mean_reflected(:,:,t) = HMean_AP_RIS(:,:,t) * diag(theta_aux(:)) * squeeze(HMean_RIS_UE(:, t, :));
    H_eq_aux(:,:,t) = squeeze(H_AP_UE(:,t,:)) + h_reflected(:,:,t);
    HMean_eq_aux(:,:,t) = squeeze(HMean_AP_UE(:,t,:)) + h_mean_reflected(:,:,t);
    H_eq = permute(H_eq_aux,[1,3,2]);
    HMean_eq = permute(HMean_eq_aux,[1,3,2]);
    for k = 1:K
        H_eq_aux1 = H_eq(:,t,k);
        H_eq_aux2 = reshape(H_eq_aux1,N_AP,L);
        HMean_eq_aux1 = HMean_eq(:,t,k);
        HMean_eq_aux2 = reshape(HMean_eq_aux1,N_AP,L);
        for l = 1:L
            R_eq(:,:,l,k) = R_eq(:,:,l,k) + (H_eq_aux2(:,l)- HMean_eq_aux2(:,l)).*(H_eq_aux2(:,l)-HMean_eq_aux2(:,l))';
        end
    end
end
R_eq = R_eq / nbrOfRealizations;