function [thetaMatrix] = PhaseCalc(H_AP_UE, H_cascade, risAssignment, N_AP, N_RIS, Ngroup, groupRIS_size, L, S, nbrOfRealizations, p, N_V_RIS, N_H_RIS)


if(groupRIS_size > 1)
    thetaMatrix = zeros(N_RIS,S,nbrOfRealizations);
    [thetaMatrix_temp] = PhaseSelect(nbrOfRealizations,H_AP_UE,H_cascade,risAssignment,S,Ngroup,p,N_AP,L);
    g_V = sqrt(groupRIS_size);
    g_H = sqrt(groupRIS_size);
    
    for t = 1:nbrOfRealizations
        for m = 1:S
            % 1. Reconstruir la grilla 2D del grupo (N_V_group x N_H_group)
            theta_group_2D = reshape(thetaMatrix_temp(:,m,t), N_V_RIS/g_V, N_H_RIS/g_H);
            
            % 2. Expandir la grilla 2D al tamaño real de la RIS
            theta_expanded_2D = repelem(theta_group_2D, g_V, g_H);
            
            % 3. Aplanar de vuelta a un vector 1D (columna por columna automáticamente)
            thetaMatrix(:,m,t) = theta_expanded_2D(:); 
        end
    end
else
    [thetaMatrix] = PhaseSelect(nbrOfRealizations,H_AP_UE,H_cascade,risAssignment,S,N_RIS,p,N_AP,L);
end